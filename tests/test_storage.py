"""Where OncoMOSAIC writes: data folder follows the results drive, temp stays in the results,
and on Windows an existing WSL distribution is used instead of installing a new one."""
import os
import tempfile
from pathlib import Path

from oncomosaic import config, extras, settings, wsl


def test_data_home_follows_results_volume(tmp_path, monkeypatch):
    monkeypatch.delenv("ONCOMOSAIC_HOME", raising=False)
    monkeypatch.setattr(config, "default_home", lambda: tmp_path / "default")
    # same volume as the default -> the default folder
    assert config.home_for(tmp_path / "res") == tmp_path / "default"
    # another volume -> a folder on that volume
    monkeypatch.setattr(config, "_volume", lambda p: "OTHER" if "elsewhere" in str(p) else "SYS")
    monkeypatch.setattr(config, "_mount_root", lambda p: tmp_path / "elsewhere_root")
    got = config.home_for(tmp_path / "elsewhere" / "res")
    assert got == tmp_path / "elsewhere_root" / "OncoMOSAIC_data" and got.is_dir()


def test_saved_and_env_data_dir(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "_file", lambda: tmp_path / "settings.json")
    monkeypatch.delenv("ONCOMOSAIC_HOME", raising=False)
    assert not config.explicit_home()
    settings.put("data_dir", str(tmp_path / "saved"))
    assert config.data_home() == tmp_path / "saved" and config.explicit_home()
    monkeypatch.setenv("ONCOMOSAIC_HOME", str(tmp_path / "env"))
    assert config.data_home() == tmp_path / "env"


def test_scratch_redirects_every_temp(tmp_path, monkeypatch):
    for k in ("ONCOMOSAIC_TMP", "TMPDIR", "TMP", "TEMP"):
        monkeypatch.delenv(k, raising=False)
    old = tempfile.tempdir
    try:
        config.use_scratch(tmp_path / "results" / "tmp")
        t = str(tmp_path / "results" / "tmp")
        assert all(os.environ[k] == t for k in ("ONCOMOSAIC_TMP", "TMPDIR", "TMP", "TEMP"))
        assert tempfile.gettempdir() == t
        from oncomosaic.tools import sort_tmp
        assert sort_tmp().startswith(t)
    finally:
        tempfile.tempdir = old


LIST = ("  NAME              STATE           VERSION\n"
        "* docker-desktop    Stopped         2\n"
        "  Ubuntu-24.04      Stopped         2\n"
        "  Ubuntu            Running         1\n"
        "  OncoMOSAIC        Stopped         2\n").encode("utf-16-le")


class _R:
    def __init__(self, out): self.stdout, self.stderr, self.returncode = out, b"", 0


def test_existing_distro_preferred_over_private_image(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "_file", lambda: tmp_path / "s.json")
    monkeypatch.delenv("ONCOMOSAIC_WSL_DISTRO", raising=False)
    monkeypatch.setattr(wsl, "_wsl", lambda *a, **k: _R(LIST))
    names = [r["name"] for r in wsl.distros()]
    assert names == ["docker-desktop", "Ubuntu-24.04", "Ubuntu", "OncoMOSAIC"]
    # docker-desktop is the default but never used; the WSL2 user distribution wins
    assert wsl.user_distro() == "Ubuntu-24.04"
    settings.put("wsl_distro", "Ubuntu")
    assert wsl.user_distro() == "Ubuntu"
    monkeypatch.setattr(wsl, "_wsl", lambda *a, **k: _R("  NAME STATE VERSION\n* docker-desktop Stopped 2\n"
                                                         .encode("utf-16-le")))
    assert wsl.user_distro() is None


def test_tools_run_in_chosen_distro(monkeypatch):
    monkeypatch.setattr(wsl, "is_windows", lambda: True)
    monkeypatch.setattr(wsl, "_ACTIVE", {"distro": "Ubuntu", "root": "/mnt/e/OncoMOSAIC_data/runtime/x"})
    monkeypatch.setenv("ONCOMOSAIC_TMP", "E:\\res\\tmp")
    c = extras.cmd("STAR", "--version")
    assert c[:4] == ["wsl.exe", "-d", "Ubuntu", "--"]
    assert "TMPDIR=/mnt/e/res/tmp" in c
    assert c[-2] == "/mnt/e/OncoMOSAIC_data/runtime/x/main/bin/STAR"


def test_installer_choice_is_the_data_folder(tmp_path, monkeypatch):
    import sys
    from oncomosaic import config, settings
    monkeypatch.delenv("ONCOMOSAIC_HOME", raising=False)
    monkeypatch.setattr(settings, "get", lambda k, d=None: d)
    exe = tmp_path / "app" / "OncoMOSAIC.exe"; exe.parent.mkdir(); exe.write_text("")
    (exe.parent / "data_dir.txt").write_text("\ufeffD:\\OncoMOSAIC_data\r\n", "utf-8")
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    monkeypatch.setattr(sys, "executable", str(exe))
    assert config.installer_home() == "D:\\OncoMOSAIC_data"
    assert config.explicit_home() and str(config.data_home()) == "D:\\OncoMOSAIC_data"


def test_deepvariant_runs_from_the_pack_not_a_container(tmp_path, monkeypatch):
    from oncomosaic import extras, wsl
    monkeypatch.setenv("ONCOMOSAIC_HOME", str(tmp_path))
    monkeypatch.setattr(wsl, "is_windows", lambda: False)
    c = extras.dv_cmd("call_variants", "--checkpoint", extras.dv_model("WES"))
    assert c[0].endswith("deepvariant-linux-x64/deepvariant/bin/dv".replace("/", __import__("os").sep)) or c[0].endswith("bin/dv")
    assert c[1] == "call_variants" and c[-1].replace("\\", "/").endswith("opt/models/wes")
    assert not any(x in ("docker", "apptainer", "singularity") for x in c)
    monkeypatch.setattr(wsl, "is_windows", lambda: True)
    monkeypatch.setattr(wsl, "active", lambda: ("Ubuntu-24.04", "/x"))
    monkeypatch.setenv("ONCOMOSAIC_HOME", "E:\\OncoMOSAIC_data")
    monkeypatch.setenv("ONCOMOSAIC_TMP", "E:\\res\\tmp")
    w = extras.dv_cmd("make_examples", "--task", 0)
    assert w[:4] == ["wsl.exe", "-d", "Ubuntu-24.04", "--"] and "TMPDIR=/mnt/e/res/tmp" in w
    assert "/mnt/e/OncoMOSAIC_data/runtime/extras-1/deepvariant-linux-x64/deepvariant/bin/dv" in w
