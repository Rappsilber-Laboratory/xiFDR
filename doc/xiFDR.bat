@echo off
setlocal EnableDelayedExpansion

set "mypath=%~dp0"
set "LATEST_FILE="
set "LATEST_VERSION="

for /f "delims=" %%F in ('dir /b /a-d "%mypath%xiFDR-*.jar" 2^>nul') do (
    set "FILE=%%F"
    set "VERSION=!FILE:xiFDR-=!"
    set "VERSION=!VERSION:.jar=!"

    echo Checking !FILE! version !VERSION!

    if not defined LATEST_VERSION (
        set "LATEST_FILE=!FILE!"
        set "LATEST_VERSION=!VERSION!"
    ) else (
        call :IsNewer "!VERSION!" "!LATEST_VERSION!" RESULT

        if "!RESULT!"=="1" (
            set "LATEST_FILE=!FILE!"
            set "LATEST_VERSION=!VERSION!"
        )
    )
)

if not defined LATEST_FILE (
    echo No xiFDR JAR files found.
    exit /b 1
)

echo Latest version: !LATEST_VERSION!
echo JAR: !LATEST_FILE!

java -Dfile.encoding=UTF-8 -Xmx3g -jar "%mypath%!LATEST_FILE!"
if NOT ["%errorlevel%"]==["0"] (
    pause
    exit /b %errorlevel%
)
exit


:IsNewer
set "CANDIDATE=%~1"
set "CURRENT=%~2"

if not defined CURRENT (
    set "%~3=1"
    exit /b
)

for /f "tokens=1-3 delims=." %%a in ("%CANDIDATE%") do (
    set "C1=%%a"
    set "C2=%%b"
    set "C3=%%c"
)

for /f "tokens=1-3 delims=." %%a in ("%CURRENT%") do (
    set "V1=%%a"
    set "V2=%%b"
    set "V3=%%c"
)

if !C1! GTR !V1! set "%~3=1"&exit /b
if !C1! LSS !V1! set "%~3=0"&exit /b
if !C2! GTR !V2! set "%~3=1"&exit /b
if !C2! LSS !V2! set "%~3=0"&exit /b
if !C3! GTR !V3! set "%~3=1"&exit /b

set "%~3=0"
exit /b

