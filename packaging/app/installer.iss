#define AppVersion GetEnv("APP_VERSION")
[Setup]
AppId={{6C2B7E4A-91D3-4B8E-A5F1-0C3D2E7F9A14}
AppName=OncoMOSAIC
AppVersion={#AppVersion}
AppPublisher=arnabmukho
DefaultDirName={autopf}\OncoMOSAIC
DefaultGroupName=OncoMOSAIC
OutputBaseFilename=OncoMOSAIC-{#AppVersion}-windows-x64-setup
OutputDir=..\..\release
SetupIconFile=icon.ico
Compression=lzma2/ultra64
SolidCompression=yes
DiskSpanning=no
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequiredOverridesAllowed=dialog
ChangesEnvironment=yes
LicenseFile=..\..\LICENSE
[Files]
Source: "..\..\dist\OncoMOSAIC\*"; DestDir: "{app}"; Flags: recursesubdirs ignoreversion
[Icons]
Name: "{group}\OncoMOSAIC"; Filename: "{app}\OncoMOSAIC.exe"
Name: "{autodesktop}\OncoMOSAIC"; Filename: "{app}\OncoMOSAIC.exe"; Tasks: desktopicon
[Tasks]
Name: desktopicon; Description: "Create a desktop shortcut"
Name: addpath; Description: "Add oncomosaic-cli to PATH"
Name: wsl; Description: "Turn on WSL2 now for the optional Linux-only tools (STAR, Strelka2, VEP). Needs administrator rights and may ask for a restart. Not needed for the standard pipeline; if you already use WSL, your existing Linux is used."; Flags: unchecked; Check: WslTaskAvailable
[Registry]
Root: HKCU; Subkey: "Environment"; ValueType: expandsz; ValueName: "Path"; ValueData: "{olddata};{app}"; Tasks: addpath; Check: NeedsAddPath(ExpandConstant('{app}'))
[Code]
var WslChecked, WslOk: boolean;

function WslReady(): boolean;
var Code: integer;
begin
  { wsl.exe can wait for a keypress ("press any key to install") when WSL is absent, so
    probe it with stdin from NUL and a hard 20 s limit. Cached: Inno evaluates Check
    functions several times. }
  if not WslChecked then begin
    WslOk := Exec(ExpandConstant('{sys}\WindowsPowerShell\v1.0\powershell.exe'),
      '-NoProfile -NonInteractive -Command "$p = Start-Process -FilePath cmd.exe ' +
      '-ArgumentList ''/c wsl.exe --status <NUL >NUL 2>&1'' -WindowStyle Hidden -PassThru; ' +
      'if (-not $p.WaitForExit(20000)) { $p.Kill(); exit 1 }; exit $p.ExitCode"',
      '', SW_HIDE, ewWaitUntilTerminated, Code) and (Code = 0);
    WslChecked := True;
  end;
  Result := WslOk;
end;

function WslTaskAvailable(): boolean;
begin
  { never enable a Windows feature unattended: silent installs skip WSL2 (the app sets it
    up on first use of a Linux-only tool) }
  if WizardSilent then Result := False
  else Result := not WslReady;
end;

procedure EnableWsl();
var Code: integer;
begin
  { platform only; OncoMOSAIC imports its own small read-only Linux image on first use }
  if not ShellExec('runas', ExpandConstant('{sys}\wsl.exe'), '--install --no-distribution', '', SW_SHOW,
                   ewWaitUntilTerminated, Code) then
    MsgBox('WSL2 could not be enabled automatically. The core pipeline works without it; ' +
           'Linux-only tools stay unavailable until WSL2 is installed.', mbInformation, MB_OK)
  else if Code = 3010 then
    MsgBox('WSL2 was enabled. Please restart Windows before using Strelka2, DeepVariant or STAR.', mbInformation, MB_OK);
end;

procedure CurStepChanged(CurStep: TSetupStep);
begin
  if (CurStep = ssPostInstall) and WizardIsTaskSelected('wsl') then EnableWsl();
end;

function NeedsAddPath(P: string): boolean;
var OrigPath: string;
begin
  if not RegQueryStringValue(HKCU, 'Environment', 'Path', OrigPath) then begin Result := True; exit; end;
  Result := Pos(';' + Uppercase(P) + ';', ';' + Uppercase(OrigPath) + ';') = 0;
end;
[Run]
Filename: "{app}\OncoMOSAIC.exe"; Description: "Launch OncoMOSAIC"; Flags: nowait postinstall skipifsilent
