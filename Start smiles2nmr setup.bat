@echo off
rem Double-click to open the smiles2nmr setup window with Python (no .exe needed).
rem Keep the black window open while you use the program; problems are shown in it
rem and saved in start_log.txt next to this file.
setlocal
cd /d "%~dp0"
set "LOG=%~dp0start_log.txt"
echo smiles2nmr setup started %date% %time% > "%LOG%"

rem ---- find a Python that works (the py launcher first, then python on PATH)
set "PY="
for %%P in ("py -3" "python" "python3") do (
    if not defined PY (
        %%~P -c "import sys" >nul 2>nul && set "PY=%%~P"
    )
)
if not defined PY (
    echo.
    echo   Python was not found from this window.
    echo   Either install Python from python.org ^(tick "Add python.exe to PATH"^),
    echo   or open smiles2nmr_gui.py in VS Code and press Run.
    echo Python not found >> "%LOG%"
    echo.
    pause
    exit /b 1
)
for /f "delims=" %%V in ('%PY% -c "import sys; print(sys.executable)"') do set "PYEXE=%%V"
echo   Using Python: %PYEXE%
echo Python: %PYEXE% >> "%LOG%"

rem ---- check the packages
%PY% -c "import tkinter, rdkit, numpy" >nul 2>>"%LOG%"
if errorlevel 1 (
    echo.
    echo   This Python is missing rdkit / numpy ^(or tkinter^).
    echo   It may not be the Python that VS Code uses.
    choice /C YN /M "  Install rdkit numpy pillow matplotlib openpyxl into it now"
    if errorlevel 2 goto :vscode
    %PY% -m pip install rdkit numpy pillow matplotlib openpyxl
    %PY% -c "import tkinter, rdkit, numpy" >nul 2>>"%LOG%"
    if errorlevel 1 goto :vscode
)

echo   Opening the window ... ^(keep this black window open; close it after the program^)
%PY% smiles2nmr_gui.py 2>>"%LOG%"
if errorlevel 1 (
    echo.
    echo   The program stopped with an error. Details:
    echo   ------------------------------------------------------------
    type "%LOG%"
    echo   ------------------------------------------------------------
    echo   Please send a screenshot of this window.
    pause
)
exit /b 0

:vscode
echo.
echo   Open smiles2nmr_gui.py in VS Code and press Run instead ^(it uses VS Code's Python^).
echo   If it says a package is missing, run in the VS Code terminal:
echo       pip install rdkit numpy pillow matplotlib openpyxl
echo.
pause
exit /b 1
