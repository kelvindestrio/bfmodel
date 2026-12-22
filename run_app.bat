@echo off
REM Runs the Blast Furnace Model with Python (no .exe needed). Works WITHOUT internet in these cases:
REM   A. the libraries were installed before (folder .venv), or
REM   B. a Python on this PC already has them (for example Anaconda: numpy, scipy, pandas, matplotlib, PyQt5), or
REM   C. a folder "wheels" next to this file holds the downloaded libraries (made with make_offline_pack.bat).
REM Only when none of these works it downloads the libraries (pypi.org, then the Tsinghua mirror).
setlocal EnableDelayedExpansion
cd /d "%~dp0"
set "CHECK=import numpy, scipy, pandas, matplotlib, importlib.util as u; assert u.find_spec('PySide6') or u.find_spec('PyQt5')"

REM ---------- A. environment from an earlier run ----------
if exist ".venv\install_ok.txt" (
  call .venv\Scripts\activate.bat
  goto :run
)

REM ---------- B. a Python that already has everything (no internet needed) ----------
for %%P in ("%USERPROFILE%\anaconda3" "%USERPROFILE%\miniconda3" "%LOCALAPPDATA%\anaconda3" "%LOCALAPPDATA%\miniconda3" "%ProgramData%\anaconda3" "%ProgramData%\miniconda3" "C:\anaconda3" "C:\ProgramData\Anaconda3") do (
  if exist "%%~P\python.exe" (
    set "PATH=%%~P;%%~P\Library\mingw-w64\bin;%%~P\Library\usr\bin;%%~P\Library\bin;%%~P\Scripts;!PATH!"
    "%%~P\python.exe" -c "%CHECK%" >nul 2>&1 && (
      echo Using the Python of %%~P (libraries already installed, no internet needed^)
      "%%~P\python.exe" app.py
      goto :after
    )
  )
)
for %%V in (3.12 3.11 3.13 3.10 3) do (
  py -%%V -c "%CHECK%" >nul 2>&1 && (
    echo Using Python %%V (libraries already installed, no internet needed^)
    py -%%V app.py
    goto :after
  )
)
python -c "%CHECK%" >nul 2>&1 && (
  echo Using python on PATH (libraries already installed, no internet needed^)
  python app.py
  goto :after
)

REM ---------- find a Python to make the private environment ----------
set "PY="
for %%V in (3.12 3.11 3.13 3.10) do (
  if not defined PY (
    py -%%V -c "import sys" >nul 2>&1 && set "PY=py -%%V"
  )
)
if not defined PY (
  python -c "import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)" >nul 2>&1 && set "PY=python"
)
if not defined PY goto :nopython
echo Using Python: %PY%

if exist .venv (
  echo An earlier install did not finish. Removing it and starting again ...
  rmdir /s /q .venv
)
echo Creating a private Python environment in .venv ...
%PY% -m venv .venv || goto :novenv
call .venv\Scripts\activate.bat

REM ---------- C. offline install from the "wheels" folder ----------
if exist "wheels\" (
  echo Installing the libraries from the wheels folder (no internet needed^) ...
  python -m pip install --no-index --find-links wheels -r requirements.txt || goto :failwheels
  goto :installed
)

REM ---------- D. online install ----------
python -m pip install --upgrade pip
echo Installing the libraries (about 300 MB, a few minutes) ...
python -m pip install --default-timeout=60 -r requirements.txt
if errorlevel 1 (
  echo.
  echo The download from pypi.org failed. Trying the Tsinghua mirror ...
  python -m pip install --default-timeout=60 -i https://pypi.tuna.tsinghua.edu.cn/simple -r requirements.txt || goto :fail
)

:installed
python -c "%CHECK%" || goto :fail
echo ok> ".venv\install_ok.txt"

:run
python app.py
:after
if errorlevel 1 (
  echo.
  echo The program stopped with an error. Please copy the text above and send it to Claude.
  pause
)
goto :eof

:nopython
echo Python 3.10 or newer was not found, and no Anaconda was found.
echo Install Python 3.12 from https://www.python.org/downloads/ (tick "Add python.exe to PATH"^),
echo or use the BlastFurnaceModel.exe built by GitHub (see README), which needs no Python at all.
pause
goto :eof
:novenv
echo Could not create the .venv folder. Move this folder to a simple path, e.g. C:\BlastFurnaceModel, and try again.
pause
goto :eof
:failwheels
echo.
echo The wheels folder does not fit this Python. Make it again with make_offline_pack.bat for the same Python version.
rmdir /s /q .venv
pause
goto :eof
:fail
echo.
echo Installing the libraries failed (no internet?). Options without internet:
echo   - use the BlastFurnaceModel.exe built by GitHub (see README), or
echo   - on a PC with internet run make_offline_pack.bat, then copy the wheels folder here.
echo Please copy the text above and send it to Claude if you need help.
if exist .venv rmdir /s /q .venv
pause
