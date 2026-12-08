; Inno Setup script for the smiles2nmr setup window. build_windows_exe.bat runs this for you.
; It installs for the current user only (no administrator rights needed), into
; %LOCALAPPDATA%\Programs\smiles2nmr_setup, with a Start menu entry and an optional desktop icon.

[Setup]
AppName=smiles2nmr setup
AppVersion=1.0
AppPublisher=smiles2nmr
DefaultDirName={localappdata}\Programs\smiles2nmr_setup
DefaultGroupName=smiles2nmr setup
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
OutputDir=installer_output
OutputBaseFilename=smiles2nmr_setup_installer
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
SetupIconFile=assets\logo.ico
UninstallDisplayIcon={app}\smiles2nmr_setup.exe

[Tasks]
Name: "desktopicon"; Description: "Put a shortcut on the desktop"; GroupDescription: "Shortcuts:"

[Files]
Source: "dist\smiles2nmr_setup\*"; DestDir: "{app}"; Flags: recursesubdirs createallsubdirs ignoreversion

[Icons]
Name: "{autoprograms}\smiles2nmr setup"; Filename: "{app}\smiles2nmr_setup.exe"
Name: "{autodesktop}\smiles2nmr setup"; Filename: "{app}\smiles2nmr_setup.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\smiles2nmr_setup.exe"; Description: "Start smiles2nmr setup now"; Flags: nowait postinstall skipifsilent
