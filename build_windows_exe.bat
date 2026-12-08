@echo off
rem ==========================================================================================
rem  Builds the Windows program (and, if Inno Setup is installed, a Setup .exe installer)
rem  for smiles2nmr_gui.py.  Double-click this file.  It takes 5-15 minutes the first time.
rem
rem  Needs: Python 3.10-3.13 from python.org (the one VS Code uses is fine) and an internet
rem  connection.  It does not touch the Python you use for your calculations: everything is
rem  installed into a private folder ".buildenv" next to this file.
rem ==========================================================================================
setlocal
cd /d "%~dp0"

set "PY=python"
where py >nul 2>nul
if %errorlevel%==0 set "PY=py -3"

echo.
echo [1/5] Making a private Python environment in .buildenv ...
if not exist ".buildenv\Scripts\python.exe" (
    %PY% -m venv .buildenv
    if errorlevel 1 goto :nopython
)
set "BPY=.buildenv\Scripts\python.exe"

echo.
echo [2/5] Installing rdkit, numpy, pillow, matplotlib, openpyxl and pyinstaller into it ...
"%BPY%" -m pip install --upgrade pip
"%BPY%" -m pip install rdkit numpy pillow matplotlib openpyxl pyinstaller
if errorlevel 1 goto :failed

echo.
echo [3/5] Getting xtb 6.7.1 for ORCA's GOAT conformer search (official release, about 38 MB) ...
if exist "xtb_bundle\xtb.exe" (
    echo   already downloaded, using xtb_bundle
) else (
    "%BPY%" smiles2nmr_gui.py --fetch-xtb xtb_bundle
    if errorlevel 1 echo   WARNING: xtb could not be downloaded. The program is built without it; its "Set up xtb" button will download it later.
)

echo.
echo [4/5] Building dist\smiles2nmr_setup\smiles2nmr_setup.exe ...
"%BPY%" -m PyInstaller --noconfirm --clean --windowed --name smiles2nmr_setup ^
    --collect-all rdkit --collect-submodules PIL --hidden-import numpy ^
    --hidden-import matplotlib.pyplot --hidden-import matplotlib.backends.backend_agg --hidden-import matplotlib.backends.backend_pdf --hidden-import matplotlib.backends.backend_tkagg ^
    --collect-submodules openpyxl ^
    --icon assets\logo.ico --add-data "assets;assets" --add-data "smiles2nmr_vscode.py;." smiles2nmr_gui.py
if errorlevel 1 goto :failed
rem the pipeline next to the .exe is the one that is used, so it can be updated without a rebuild
copy /y smiles2nmr_vscode.py "dist\smiles2nmr_setup\" >nul
rem xtb goes next to the .exe; the program's "Set up xtb for GOAT" button copies it into the ORCA folder
if exist "xtb_bundle\xtb.exe" xcopy /e /i /y /q xtb_bundle "dist\smiles2nmr_setup\xtb" >nul
rem "build" only holds PyInstaller's half-finished copy, which cannot run: remove it so nobody starts it
if exist build rmdir /s /q build
if exist smiles2nmr_setup.spec del /q smiles2nmr_setup.spec

echo.
echo [5/5] Making the installer ...
set "ISCC="
if exist "%ProgramFiles(x86)%\Inno Setup 6\ISCC.exe" set "ISCC=%ProgramFiles(x86)%\Inno Setup 6\ISCC.exe"
if exist "%ProgramFiles%\Inno Setup 6\ISCC.exe" set "ISCC=%ProgramFiles%\Inno Setup 6\ISCC.exe"
if exist "%LOCALAPPDATA%\Programs\Inno Setup 6\ISCC.exe" set "ISCC=%LOCALAPPDATA%\Programs\Inno Setup 6\ISCC.exe"
if not defined ISCC (
    echo   Inno Setup 6 is not installed, so no installer was made.
    echo.
    echo   THE PROGRAM IS READY:  dist\smiles2nmr_setup\smiles2nmr_setup.exe
    echo   ^(a window with that folder opens now; double-click smiles2nmr_setup.exe in it^)
    start "" explorer "%~dp0dist\smiles2nmr_setup"
    echo   ^(copy the whole dist\smiles2nmr_setup folder anywhere and double-click the .exe^).
    echo   For a Setup .exe: install Inno Setup 6 from jrsoftware.org, or in a terminal run
    echo       winget install JRSoftware.InnoSetup
    echo   and double-click this file again.
    goto :done
)
"%ISCC%" installer.iss
if errorlevel 1 goto :failed
echo.
echo   Installer ready: installer_output\smiles2nmr_setup_installer.exe  (double-click it to install)
echo   Or run the program without installing: dist\smiles2nmr_setup\smiles2nmr_setup.exe
start "" explorer "%~dp0installer_output"
goto :done

:nopython
echo.
echo   Python was not found. Install Python 3.12 from python.org (tick "Add python.exe to PATH")
echo   and double-click this file again.
goto :done

:failed
echo.
echo   Something went wrong - see the messages above.

:done
echo.
pause
