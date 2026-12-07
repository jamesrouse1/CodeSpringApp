@echo off
setlocal
set "gitbash="
for /f "delims=" %%G in ('where git.exe 2^>nul') do (
    if not defined gitbash if exist "%%~dpG..\bin\bash.exe" set "gitbash=%%~dpG..\bin\bash.exe"
)
for %%D in ("%ProgramFiles%\Git" "%LocalAppData%\Programs\Git" "%ProgramFiles(x86)%\Git") do (
    if not defined gitbash if exist "%%~D\bin\bash.exe" set "gitbash=%%~D\bin\bash.exe"
)
if not defined gitbash (
    echo Install Git for Windows with Git Bash and bundled OpenSSH, then reopen this file.
    pause
    exit /b 1
)
pushd "%~dp0" || exit /b 1
set "CHERE_INVOKING=1"
"%gitbash%" --login -c "bash ./bin/codespring"
set "result=%errorlevel%"
popd
if not "%result%"=="0" pause
exit /b %result%
