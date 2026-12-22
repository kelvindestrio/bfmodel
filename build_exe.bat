@echo off
REM Builds ONE file, BlastFurnaceModel.exe, that runs on any Windows PC without installing anything.
REM Needs Python and internet only here, once. Result: dist\BlastFurnaceModel.exe
REM If the download from pypi.org fails (slow or blocked, e.g. in China), it tries the Tsinghua mirror.
setlocal
cd /d "%~dp0"

set "PY="
for %%V in (3.12 3.11 3.13 3) do (
  if not defined PY (
    py -%%V -c "import sys" >nul 2>&1 && set "PY=py -%%V"
  )
)
if not defined PY (
  python -c "import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)" >nul 2>&1 && set "PY=python"
)
if not defined PY goto :nopython

if not exist .venv (
  %PY% -m venv .venv || goto :fail
)
call .venv\Scripts\activate.bat
python -m pip install --upgrade pip
python -m pip install --default-timeout=60 -r requirements.txt pyinstaller
if errorlevel 1 (
  echo The download from pypi.org failed. Trying the Tsinghua mirror ...
  python -m pip install --default-timeout=60 -i https://pypi.tuna.tsinghua.edu.cn/simple -r requirements.txt pyinstaller || goto :fail
)
echo Testing the app before building (about 1 minute) ...
set "QT_QPA_PLATFORM=offscreen"
python app.py --selftest
type selftest.log | findstr /C:"SELFTEST"
set "QT_QPA_PLATFORM="
python -m PyInstaller --noconfirm --clean --windowed --onefile --name BlastFurnaceModel ^
  --hidden-import openpyxl --collect-submodules scipy.integrate ^
  --exclude-module tkinter --exclude-module PyQt5 --exclude-module PyQt6 ^
  app.py || goto :fail
echo.
copy /y README.md dist\README.md >nul
echo Done. The program is: dist\BlastFurnaceModel.exe
echo It is ONE file: copy it anywhere (USB stick, another PC) and double-click it. Nothing to install.
echo (The first start takes 10-20 s because the file unpacks itself.)
pause
goto :eof
:nopython
echo Python 3.10 or newer was not found.
echo Install Python 3.12 from https://www.python.org/downloads/ and tick "Add python.exe to PATH".
pause
goto :eof
:fail
echo Something went wrong. Scroll up to see the error message and send it to Claude.
pause
