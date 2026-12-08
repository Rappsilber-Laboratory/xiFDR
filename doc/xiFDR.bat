@echo off
setlocal EnableDelayedExpansion

set "mypath=%~dp0"
set "LATEST_FILE="
set "LATEST_VERSION="

rem only the jar-with-dependencies can be started on its own
for /f "delims=" %%F in ('dir /b /a-d "%mypath%xiFDR-*-jar-with-dependencies.jar" 2^>nul') do (
    set "FILE=%%F"
    set "VERSION=!FILE:xiFDR-=!"
    set "VERSION=!VERSION:-jar-with-dependencies.jar=!"
    rem drop qualifiers such as -SNAPSHOT
    for /f "delims=-" %%V in ("!VERSION!") do set "VERSION=%%V"

    echo Checking !FILE! version !VERSION!

    call :IsNewer "!VERSION!" "!LATEST_VERSION!" RESULT
    if "!RESULT!"=="1" (
        set "LATEST_FILE=!FILE!"
        set "LATEST_VERSION=!VERSION!"
    )
)

if not defined LATEST_FILE (
    echo No xiFDR-*-jar-with-dependencies.jar found in %mypath%
    pause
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


rem :IsNewer candidate current result - result=1 if candidate is newer than current
:IsNewer
set "%~3=0"
if "%~2"=="" (
    set "%~3=1"
    exit /b
)
rem append .0.0.0 so that missing parts count as 0 (for /f leaves missing tokens unexpanded)
for /f "tokens=1-4 delims=." %%a in ("%~1.0.0.0") do (
    set "C1=%%a" & set "C2=%%b" & set "C3=%%c" & set "C4=%%d"
)
for /f "tokens=1-4 delims=." %%a in ("%~2.0.0.0") do (
    set "V1=%%a" & set "V2=%%b" & set "V3=%%c" & set "V4=%%d"
)
if !C1! GTR !V1! set "%~3=1"&exit /b
if !C1! LSS !V1! exit /b
if !C2! GTR !V2! set "%~3=1"&exit /b
if !C2! LSS !V2! exit /b
if !C3! GTR !V3! set "%~3=1"&exit /b
if !C3! LSS !V3! exit /b
if !C4! GTR !V4! set "%~3=1"&exit /b
exit /b
