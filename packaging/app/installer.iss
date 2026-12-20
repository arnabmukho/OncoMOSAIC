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
[Registry]
Root: HKCU; Subkey: "Environment"; ValueType: expandsz; ValueName: "Path"; ValueData: "{olddata};{app}"; Tasks: addpath; Check: NeedsAddPath(ExpandConstant('{app}'))
[Code]
function NeedsAddPath(P: string): boolean;
var OrigPath: string;
begin
  if not RegQueryStringValue(HKCU, 'Environment', 'Path', OrigPath) then begin Result := True; exit; end;
  Result := Pos(';' + Uppercase(P) + ';', ';' + Uppercase(OrigPath) + ';') = 0;
end;
[Run]
Filename: "{app}\OncoMOSAIC.exe"; Description: "Launch OncoMOSAIC"; Flags: nowait postinstall skipifsilent
