"""Negative tests for explicit publication dependencies; no style fallbacks."""
import importlib.metadata
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
from visualization.common import VisualizationError
from visualization.kslice_parser import KSliceMetadata, load_matrix
from visualization.pdf_validation import PDFValidationError, verify_preview_dependencies
from visualization.response_parser import load_response
from visualization.style import check_environment, resolve_style


class PublicationEnvironmentTests(unittest.TestCase):
    def test_missing_python_dependency_is_an_error(self):
        result = subprocess.run(
            [sys.executable, "-I", "-S", str(ROOT / "scripts/visualization/check_environment.py")],
            capture_output=True, text=True, check=False,
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Publication environment preflight failed", result.stderr)

    def test_missing_required_font_is_an_error(self):
        with patch("matplotlib.font_manager.findfont", side_effect=ValueError("missing")):
            with self.assertRaisesRegex(VisualizationError, "required font is unavailable"):
                check_environment(resolve_style())

    def test_missing_latex_is_an_error(self):
        with patch("matplotlib.font_manager.findfont", return_value="Times New Roman.ttf"):
            with patch("visualization.style.shutil.which", return_value=None):
                with self.assertRaisesRegex(VisualizationError, "requires latex, pdflatex, dvipng and kpsewhich"):
                    check_environment(resolve_style())

    def test_missing_tex_package_is_an_error(self):
        missing = subprocess.CompletedProcess([], 1, "", "not found")
        with patch("matplotlib.font_manager.findfont", return_value="Times New Roman.ttf"):
            with patch("visualization.style.shutil.which", return_value="tool"):
                with patch("visualization.style.subprocess.run", return_value=missing):
                    with self.assertRaisesRegex(VisualizationError, "required LaTeX package is unavailable"):
                        check_environment(resolve_style())

    def test_png_preview_relaxes_patch_lock_while_pdf_stays_strict(self):
        import matplotlib

        mpl_dir = Path(matplotlib.__file__).resolve().parent

        class FakeDist:
            def __init__(self, version: str):
                self.version = version
                self._path = mpl_dir / "METADATA"

            def locate_file(self, rel: str):
                return mpl_dir.parent / rel

        def dist_compat(name: str):
            return FakeDist("2.4.6" if name == "numpy" else "3.11.0")

        with patch.object(importlib.metadata, "distribution", side_effect=dist_compat):
            with patch("visualization.pdf_validation.execution_identity", return_value={
                "python": sys.executable,
                "python_version": sys.version,
                "matplotlib_version": "3.11.0",
                "matplotlib_path": str(Path(matplotlib.__file__).resolve()),
                "backend_source": {"path": "dummy", "sha256": "0" * 64, "bytes": 0},
            }):
                # Strict PDF lock rejects matplotlib 3.11.0 when requirements.txt pins 3.11.1.
                with self.assertRaisesRegex(VisualizationError, "publication dependency"):
                    check_environment(resolve_style({"latex": False}), strict_pdf_lock=True)
                # Preview PNG mode accepts compatible matplotlib>=3.8 and numpy>=1.26.
                info = verify_preview_dependencies()
                self.assertEqual(info["mode"], "png_preview")
                with patch("matplotlib.font_manager.findfont", return_value="Times New Roman.ttf"):
                    check_environment(resolve_style({"latex": False}), strict_pdf_lock=False)

        def dist_too_old(name: str):
            return FakeDist("2.4.6" if name == "numpy" else "3.7.9")

        with patch.object(importlib.metadata, "distribution", side_effect=dist_too_old):
            with self.assertRaisesRegex(PDFValidationError, "required matplotlib>=3.8"):
                verify_preview_dependencies()

    def test_modern_response_and_tabular_kslice_reject_with_scope_guidance(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            shc_file = root / "spin_hall_conductivity.dat"
            shc_file.write_text(
                "# schema=wanniernlqg.spin_hall_conductivity/1\n"
                "# quantity=spin_hall_conductivity\n"
                "# units=(hbar/e) S/cm\n"
                "# mu_eV  xyz_Re\n"
                "0.0  1.23\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(VisualizationError, "read_spin_hall_result"):
                load_response(shc_file, "SHC")

            kslice_file = root / "spin_hall_conductivity_kslice.dat"
            kslice_file.write_text(
                "# schema=wanniernlqg.spin_hall_conductivity_kslice/1\n"
                "# kx ky kz xyz_Re\n"
                "0.0 0.0 0.0 1.23\n",
                encoding="utf-8",
            )
            meta = KSliceMetadata(
                path=root / "metadata.txt",
                calculation="kslice",
                k_mesh=(2, 2),
                origin=(0.0, 0.0, 0.0),
                vector_1=(1.0, 0.0, 0.0),
                vector_2=(0.0, 1.0, 0.0),
                quantity="spin_hall_conductivity",
                method="conventional",
                outputs=("spin_hall_conductivity_kslice.dat",),
                case_root=str(root),
                model_file="model_tb.dat",
                model_identity="",
                model_input_mode="text_tb",
                geometry={},
            )
            with self.assertRaisesRegex(VisualizationError, "headerless 2D"):
                load_matrix(kslice_file, meta, "kslice_real")


if __name__ == "__main__":
    unittest.main()
