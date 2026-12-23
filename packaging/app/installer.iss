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
Name: wsl; Description: "Enable WSL2 for the Linux-only tools (Strelka2, DeepVariant, STAR). Needs administrator rights and may ask for a restart."; Check: not WslReady
[Registry]
Root: HKCU; Subkey: "Environment"; ValueType: expandsz; ValueName: "Path"; ValueData: "{olddata};{app}"; Tasks: addpath; Check: NeedsAddPath(ExpandConstant('{app}'))
[Code]
function WslReady(): boolean;
var Code: integer;
begin
  { wsl --status succeeds only when the WSL2 platform is installed and enabled }
  Result := Exec(ExpandConstant('{sys}\wsl.exe'), '--status', '', SW_HIDE, ewWaitUntilTerminated, Code) and (Code = 0);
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
