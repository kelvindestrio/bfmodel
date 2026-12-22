@echo off
REM Run this ONCE on a PC WITH internet. It downloads all libraries into the folder "wheels" (about 250 MB).
REM Then copy the whole BlastFurnaceModel folder (with "wheels") to the PC without internet and double-click run_app.bat.
REM Use the SAME Python version (e.g. 3.12, 64-bit) on both PCs.
setlocal
cd /d "%~dp0"
set "PY="
for %%V in (3.12 3.11 3.13 3.10) do (
  if not defined PY (
    py -%%V -c "import sys" >nul 2>&1 && set "PY=py -%%V"
  )
)
if not defined PY (
  python -c "import sys" >nul 2>&1 && set "PY=python"
)
if not defined PY (
  echo Python was not found. Install Python 3.12 from https://www.python.org/downloads/ first.
  pause
  goto :eof
)
%PY% -c "import sys; print('Downloading for Python', sys.version.split()[0])"
%PY% -m pip download --default-timeout=60 -d wheels -r requirements.txt
if errorlevel 1 (
  echo pypi.org failed. Trying the Tsinghua mirror ...
  %PY% -m pip download --default-timeout=60 -i https://pypi.tuna.tsinghua.edu.cn/simple -d wheels -r requirements.txt || goto :fail
)
%PY% -c "import sys; open('wheels/python_version.txt','w').write(sys.version)"
echo.
echo Done. The folder "wheels" now holds everything. Copy the whole BlastFurnaceModel folder to the other PC
echo and double-click run_app.bat there (it needs the same Python version).
pause
goto :eof
:fail
echo Download failed. Check the internet connection and try again.
pause
