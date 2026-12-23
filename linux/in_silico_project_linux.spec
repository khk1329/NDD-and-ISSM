# -*- mode: python ; coding: utf-8 -*-
# Linux build spec.
# Build with: bash packaging/linux/build_linux.sh
# Result: dist/in_silico_project/ (onedir; run ./in_silico_project)

import os
from PyInstaller.utils.hooks import collect_submodules

os.environ.pop("MPLBACKEND", None)

project_dir = os.path.abspath(SPECPATH)

def p(*parts):
    return os.path.join(project_dir, *parts)

# Linux tool binaries (no .exe). Bundled only when present; otherwise the app
# falls back to seqkit / issm_matcher found in PATH at runtime.
binaries = []
for tool in ("seqkit", "issm_matcher"):
    path = p("tools", tool)
    if os.path.isfile(path):
        binaries.append((path, "tools"))
    else:
        print(f"[linux spec] WARNING: tools/{tool} not found - will rely on PATH at runtime")

datas = [
    (p("scripts", "ui", "resource_rc.py"), "ui"),
    (p("scripts", "ui", "ISSM.py"), "ui"),
    (p("scripts", "ui", "NGS_downloader.py"), "ui"),
    (p("scripts", "ui", "app_style.py"), "ui"),
    (p("scripts", "ui", "fonts"), os.path.join("ui", "fonts")),
    (p("scripts", "ui", "icons"), os.path.join("ui", "icons")),
]

optional_datas = [
    (p("IDL_mark.PNG"), "."),
    (p("LICENSE.txt"), "."),
    (p("README.md"), "."),
]
for src, dst in optional_datas:
    if os.path.exists(src):
        datas.append((src, dst))

hiddenimports = [
    "requests",
    "certifi",
    "aiofiles",
    "asyncio",
    "rapidfuzz",
    "rapidfuzz.fuzz",
    "psutil",
    "numpy",
    "pandas",
    "matplotlib",
    "matplotlib.backends.backend_agg",
    "seaborn",
    "Bio.Seq",
    "Bio.SeqIO",
    "Bio.Entrez",
    "PySide6.QtWidgets",
    "PySide6.QtCore",
    "PySide6.QtGui",
    "ui.ISSM",
    "ui.NGS_downloader",
    "ui.resource_rc",
    "ui.app_style",
    "NGS_data_downloader.launcher",
    "NGS_data_downloader.NGS_data_downloader",
    "NGS_data_downloader.sratoolkit_installer",
    "in_silico_sequence_mining.in_silico_sequence_mining",
]
hiddenimports += collect_submodules("requests")
hiddenimports += collect_submodules("rapidfuzz")

a = Analysis(
    [p("in_silico_project.py")],
    pathex=[project_dir, p("scripts")],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=["winreg", "tkinter"],
    noarchive=False,
    optimize=0,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="in_silico_project",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=False,
    name="in_silico_project",
)
