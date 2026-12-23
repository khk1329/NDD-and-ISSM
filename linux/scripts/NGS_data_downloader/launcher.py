import sys
import os
import subprocess
import urllib.request

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from NGS_data_downloader.sratoolkit_installer import SraToolkitCheckDialog
from NGS_data_downloader.NGS_data_downloader import MainApp

from PySide6.QtWidgets import QApplication, QDialog
from ui.app_style import apply_app_style


# ---------------------------
# CA bundle helpers
# ---------------------------
def _download_cacert(dest_path: str) -> str:
    """Download the latest Mozilla CA bundle published by curl to dest_path."""
    url = "https://curl.se/ca/cacert.pem"
    with urllib.request.urlopen(url, timeout=30) as r, open(dest_path, "wb") as f:
        f.write(r.read())
    return dest_path


def ensure_ca_bundle() -> str:
    """
    Get a root CA bundle, set the related environment variables and return its path.
    Uses certifi if available, otherwise saves cacert.pem under the home folder.
    """
    try:
        import certifi  # type: ignore
        ca_path = certifi.where()
    except Exception:
        cache_dir = os.path.join(os.path.expanduser("~"), ".ndd_certs")
        os.makedirs(cache_dir, exist_ok=True)
        ca_path = os.path.join(cache_dir, "cacert.pem")
        if not os.path.exists(ca_path) or os.path.getsize(ca_path) < 100_000:
            ca_path = _download_cacert(ca_path)

    # Used by Python, requests, Biopython and the SRA Toolkit (curl)
    os.environ["SSL_CERT_FILE"] = ca_path
    os.environ["REQUESTS_CA_BUNDLE"] = ca_path
    os.environ["CURL_CA_BUNDLE"] = ca_path
    os.environ["SSL_CERT_DIR"] = os.path.dirname(ca_path)
    return ca_path


def _copy_ca_to_ascii_path(ca_path: str):
    """Copy the CA bundle to an ASCII-only path; fall back to the system bundle or None."""
    import shutil
    cache_home = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    dest_dir = os.path.join(cache_home, "in_silico_project", "certs")
    if dest_dir.isascii():
        try:
            os.makedirs(dest_dir, exist_ok=True)
            dest = os.path.join(dest_dir, "cacert.pem")
            shutil.copyfile(ca_path, dest)
            return dest
        except OSError:
            pass
    system_bundle = "/etc/ssl/certs/ca-certificates.crt"
    return system_bundle if os.path.exists(system_bundle) else None


def configure_sra_toolkit_cafile(ca_path: str) -> None:
    """
    Register the CA file and folder with vdb-config,
    because the SRA Toolkit may ignore CURL_CA_BUNDLE in some environments.
    """
    if not ca_path or not os.path.exists(ca_path):
        return
    if os.name != "nt" and not ca_path.isascii():
        # vdb-config corrupts non-ASCII paths, so prefetch would not find the certificate.
        ca_path = _copy_ca_to_ascii_path(ca_path)
        if not ca_path:
            return
    try:
        subprocess.run(
            ["vdb-config", "-s", f"/http/ca-file={ca_path}"],
            check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )
        subprocess.run(
            ["vdb-config", "-s", f"/http/ca-path={os.path.dirname(ca_path)}"],
            check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )
        # Allow proxy settings from environment variables
        subprocess.run(
            ["vdb-config", "-s", "/http/proxy/env=1"],
            check=False, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )
    except Exception:
        pass


# ---------------------------
# QApplication helper
# ---------------------------
def get_app() -> QApplication:
    app = QApplication.instance()
    if app is None:
        app = QApplication(sys.argv)
    apply_app_style(app)
    return app


# ---------------------------
# Main flow
# ---------------------------
def start_gui_after_sratoolkit_check() -> None:
    app = get_app()
    dialog = SraToolkitCheckDialog()

    if dialog.exec() == QDialog.Accepted:
        ca_path = ensure_ca_bundle()
        configure_sra_toolkit_cafile(ca_path)

        main_window = MainApp()
        main_window.setWindowTitle("NGS Data Downloader")
        main_window.show()

    app.exec()


if __name__ == "__main__":
    start_gui_after_sratoolkit_check()
