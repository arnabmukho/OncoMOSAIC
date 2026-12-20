# PyInstaller spec: one folder containing the GUI and the CLI engine sharing the same runtime.
from PyInstaller.utils.hooks import collect_data_files, collect_submodules
datas = collect_data_files("oncomosaic") + collect_data_files("HTSeq")
hidden = collect_submodules("HTSeq") + ["oncomosaic.workflows.dna", "oncomosaic.workflows.rna",
                                        "oncomosaic.workflows.methylation", "oncomosaic.workflows.preprocess"]
icon = "packaging/app/icon.ico"

a_cli = Analysis(["packaging/app/entry_cli.py"], pathex=["src"], datas=datas, hiddenimports=hidden)
a_gui = Analysis(["packaging/app/entry_gui.py"], pathex=["src"], datas=datas, hiddenimports=hidden)
pyz_cli = PYZ(a_cli.pure)
pyz_gui = PYZ(a_gui.pure)
exe_cli = EXE(pyz_cli, a_cli.scripts, [], exclude_binaries=True, name="oncomosaic-cli", console=True, icon=icon)
exe_gui = EXE(pyz_gui, a_gui.scripts, [], exclude_binaries=True, name="OncoMOSAIC", console=False, icon=icon)
COLLECT(exe_cli, a_cli.binaries, a_cli.datas, exe_gui, a_gui.binaries, a_gui.datas, name="OncoMOSAIC")
