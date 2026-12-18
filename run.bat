@echo off
setlocal enabledelayedexpansion

REM Automatically locate Rscript on Windows without requiring manual PATH edits
where Rscript >nul 2>&1
if %errorlevel% equ 0 (
    Rscript scripts/run_analysis.R
    exit /b %errorlevel%
)

set "RSCRIPT_EXE="
for /d %%D in ("C:\Program Files\R\R-*") do (
    if exist "%%~fD\bin\Rscript.exe" (
        set "RSCRIPT_EXE=%%~fD\bin\Rscript.exe"
    )
)

if defined RSCRIPT_EXE (
    echo Using Rscript: "!RSCRIPT_EXE!"
    "!RSCRIPT_EXE!" scripts/run_analysis.R
    exit /b %errorlevel%
)

echo Error: Rscript not found in PATH or C:\Program Files\R\R-*\bin\Rscript.exe
echo Tip: Run with Docker instead: docker build -t luad-rnaseq . ^&^& docker run --rm -v "%cd%:/project" luad-rnaseq
exit /b 1
