; windows.iss -- Inno Setup 6 script for the Mathilda Windows installer.
;
; Compile (from the repository root, after tools/package/package.sh):
;   iscc /DSourceDir=<outdir>\stage\mathilda /DAppVersion=<version> ^
;        /DOutputDir=<outdir> tools\package\windows.iss
;
; Installs the staged bundle to {autopf}\Mathilda, keeping the bin\ + share\
; layout the executable needs (it finds its module tree at
; <exedir>\..\share\mathilda\internal). Per-user by default (no UAC prompt);
; the user may choose an all-users install. An optional task adds {app}\bin to
; the user PATH; the uninstaller removes it again.
; Output: <OutputDir>\mathilda-windows-x86_64-setup.exe

#ifndef SourceDir
  #error Pass /DSourceDir=<staged bundle root>
#endif
#ifndef AppVersion
  #define AppVersion "0"
#endif
#ifndef OutputDir
  #define OutputDir "."
#endif

[Setup]
AppId={{6F1D2C1E-3B6A-4D0E-9C55-6D8A1F3E2B71}
AppName=Mathilda
AppVersion={#AppVersion}
AppVerName=Mathilda {#AppVersion}
AppPublisher=Mathilda contributors
AppPublisherURL=https://github.com/stblake/mathilda
AppSupportURL=https://github.com/stblake/mathilda/issues
DefaultDirName={autopf}\Mathilda
DefaultGroupName=Mathilda
DisableProgramGroupPage=yes
LicenseFile={#SourceDir}\LICENSE
OutputDir={#OutputDir}
OutputBaseFilename=mathilda-windows-x86_64-setup
Compression=lzma2
SolidCompression=yes
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog commandline
ChangesEnvironment=yes
UninstallDisplayIcon={app}\bin\Mathilda.exe
WizardStyle=modern

[Tasks]
Name: "addtopath"; Description: "Add Mathilda to my PATH"; Flags: unchecked

[Files]
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{group}\Mathilda"; Filename: "{app}\bin\Mathilda.exe"; WorkingDir: "{userdocs}"
#ifexist AddBackslash(SourceDir) + "TheMathildaBook.pdf"
Name: "{group}\The Mathilda Book"; Filename: "{app}\TheMathildaBook.pdf"
#endif
Name: "{group}\README"; Filename: "{app}\README.txt"
Name: "{group}\Uninstall Mathilda"; Filename: "{uninstallexe}"

[Code]
const
  EnvKey = 'Environment';

function BinDir(): string;
begin
  Result := ExpandConstant('{app}\bin');
end;

{ True when Dir is already an entry of the user PATH (case-insensitive). }
function PathHas(Path, Dir: string): Boolean;
begin
  Result := Pos(';' + Uppercase(Dir) + ';', ';' + Uppercase(Path) + ';') > 0;
end;

procedure AddToPath();
var
  Path: string;
begin
  if not RegQueryStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', Path) then
    Path := '';
  if PathHas(Path, BinDir()) then
    exit;
  if (Path <> '') and (Copy(Path, Length(Path), 1) <> ';') then
    Path := Path + ';';
  RegWriteExpandStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', Path + BinDir());
end;

procedure RemoveFromPath();
var
  Path, Padded, Entry: string;
  P: Integer;
begin
  if not RegQueryStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', Path) then
    exit;
  Padded := ';' + Path + ';';
  Entry := ';' + BinDir() + ';';
  P := Pos(Uppercase(Entry), Uppercase(Padded));
  if P = 0 then
    exit;
  Delete(Padded, P, Length(Entry) - 1);
  { Strip the padding added above. }
  Path := Copy(Padded, 2, Length(Padded) - 2);
  RegWriteExpandStringValue(HKEY_CURRENT_USER, EnvKey, 'Path', Path);
end;

procedure CurStepChanged(CurStep: TSetupStep);
begin
  if (CurStep = ssPostInstall) and WizardIsTaskSelected('addtopath') then
    AddToPath();
end;

procedure CurUninstallStepChanged(CurUninstallStep: TUninstallStep);
begin
  if CurUninstallStep = usUninstall then
    RemoveFromPath();
end;
