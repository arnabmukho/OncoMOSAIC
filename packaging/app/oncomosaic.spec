# PyInstaller spec: one folder containing the GUI and the CLI engine sharing the same runtime.
from PyInstaller.utils.hooks import collect_data_files, collect_submodules
datas = collect_data_files("oncomosaic")
hidden = ["oncomosaic.workflows.dna", "oncomosaic.workflows.rna",
                                        "oncomosaic.workflows.methylation", "oncomosaic.workflows.preprocess"]
import os
ROOT = os.path.abspath(os.path.join(SPECPATH, "..", ".."))
icon = os.path.join(SPECPATH, "icon.ico")

a_cli = Analysis([os.path.join(SPECPATH, "entry_cli.py")], pathex=[os.path.join(ROOT, "src"), SPECPATH], datas=datas, hiddenimports=hidden)
a_gui = Analysis([os.path.join(SPECPATH, "entry_gui.py")], pathex=[os.path.join(ROOT, "src"), SPECPATH], datas=datas, hiddenimports=hidden)
pyz_cli = PYZ(a_cli.pure)
pyz_gui = PYZ(a_gui.pure)
exe_cli = EXE(pyz_cli, a_cli.scripts, [], exclude_binaries=True, name="oncomosaic-cli", console=True, icon=icon)
exe_gui = EXE(pyz_gui, a_gui.scripts, [], exclude_binaries=True, name="OncoMOSAIC", console=False, icon=icon)
COLLECT(exe_cli, a_cli.binaries, a_cli.datas, exe_gui, a_gui.binaries, a_gui.datas, name="OncoMOSAIC")
