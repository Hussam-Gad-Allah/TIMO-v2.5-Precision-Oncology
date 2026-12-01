@echo off
setlocal EnableExtensions
cd /d "%~dp0."

set "PYTHON_EXE="
if exist "%~dp0..\.venv\Scripts\python.exe" set "PYTHON_EXE=%~dp0..\.venv\Scripts\python.exe"
if not defined PYTHON_EXE if exist "E:\Research II - PhD\.venv\Scripts\python.exe" set "PYTHON_EXE=E:\Research II - PhD\.venv\Scripts\python.exe"
if not defined PYTHON_EXE (
    where python >nul 2>nul
    if %errorlevel% equ 0 set "PYTHON_EXE=python"
)

if not defined PYTHON_EXE (
    echo [ERROR] Could not find Python interpreter in .venv or PATH!
    pause
    exit /b 1
)

:menu
cls
echo ========================================================================
echo       TIMO-v2.5: NEUROMORPHIC ONCOLOGY BENCHMARK ^& RESEARCH SUITE
echo       Drosophila Connectome Dynamics for Precision Cancer Therapeutics
echo ========================================================================
echo.
echo Pan-Cancer Benchmark Track Execution:
echo   [1] Run Open-Loop CDCL Baselines [MiniSat 1a, CaDiCaL 2a, Glucose 3a]
echo   [2] Run Safety-Gated CDCL Baselines [Tracks 1b, 2b, 3b]
echo   [3] Run Full TIMO-v2.5 Fly SNN [Track 4b ONLY - 8 Biological Skills]
echo   [4] Run Ablated Fly SNN Control [Track 4a ONLY - 0 Biological Skills]
echo   [5] Run Both SNN Tracks [Tracks 4a and 4b Combined]
echo   [6] Run All 8 Tracks Combined - Full Pan-Cancer Master Benchmark
echo.
echo Interactive Engine ^& Analysis:
echo   [7] Interactive Single-Patient Oncology Solver [run_oncology_master.py]
echo   [8] Diagnostic Plot Analyzer [fly_analysis.py --latest]
echo   [9] Clean Reset Batch Runs [reset_batch.py]
echo   [10] Exit
echo.
set "opt="
set /p opt="Enter choice [1-10]: "

if "%opt%"=="1" goto run_opt1
if "%opt%"=="2" goto run_opt2
if "%opt%"=="3" goto run_opt3
if "%opt%"=="4" goto run_opt4
if "%opt%"=="5" goto run_opt5
if "%opt%"=="6" goto run_opt6
if "%opt%"=="7" goto run_opt7
if "%opt%"=="8" goto run_opt8
if "%opt%"=="9" goto run_opt9
if "%opt%"=="10" exit /b 0
goto menu

:run_opt1
"%PYTHON_EXE%" flyfly_oncology\study_runners\run_master_pan_cancer_8track_batch.py --tracks 1a,2a,3a --trajectories 5000 --noise 0.10 --max-drugs 2 --max-steps 100000 --max-restarts 100
pause
goto menu

:run_opt2
"%PYTHON_EXE%" flyfly_oncology\study_runners\run_master_pan_cancer_8track_batch.py --tracks 1b,2b,3b --trajectories 5000 --noise 0.10 --max-drugs 2 --max-steps 100000 --max-restarts 100
pause
goto menu

:run_opt3
set "USER_SEED=42"
set /p "USER_SEED=Enter Random Seed [default: 42]: "
if "%USER_SEED%"=="" set "USER_SEED=42"
set "RUN_MODE=2"
set /p "RUN_MODE=Choice [1=Fresh, 2=Resume, default: 2]: "
set "EXTRA_FLAGS="
if "%RUN_MODE%"=="1" set "EXTRA_FLAGS=--fresh"
"%PYTHON_EXE%" flyfly_oncology\study_runners\run_master_pan_cancer_8track_batch.py --tracks 4b --seed %USER_SEED% %EXTRA_FLAGS% --trajectories 5000 --noise 0.10 --max-drugs 2 --max-steps 100000 --max-restarts 100
pause
goto menu

:run_opt4
set "USER_SEED=42"
set /p "USER_SEED=Enter Random Seed [default: 42]: "
if "%USER_SEED%"=="" set "USER_SEED=42"
set "RUN_MODE=1"
set /p "RUN_MODE=Choice [1=Fresh, 2=Resume, default: 1]: "
set "EXTRA_FLAGS="
if "%RUN_MODE%"=="1" set "EXTRA_FLAGS=--fresh"
"%PYTHON_EXE%" flyfly_oncology\study_runners\run_master_pan_cancer_8track_batch.py --tracks 4a --seed %USER_SEED% %EXTRA_FLAGS% --trajectories 5000 --noise 0.10 --max-drugs 2 --max-steps 100000 --max-restarts 100
pause
goto menu

:run_opt5
set "USER_SEED=42"
set /p "USER_SEED=Enter Random Seed [default: 42]: "
if "%USER_SEED%"=="" set "USER_SEED=42"
set "RUN_MODE=2"
set /p "RUN_MODE=Choice [1=Fresh, 2=Resume, default: 2]: "
set "EXTRA_FLAGS="
if "%RUN_MODE%"=="1" set "EXTRA_FLAGS=--fresh"
"%PYTHON_EXE%" flyfly_oncology\study_runners\run_master_pan_cancer_8track_batch.py --tracks 4a,4b --seed %USER_SEED% %EXTRA_FLAGS% --trajectories 5000 --noise 0.10 --max-drugs 2 --max-steps 100000 --max-restarts 100
pause
goto menu

:run_opt6
"%PYTHON_EXE%" flyfly_oncology\study_runners\run_master_pan_cancer_8track_batch.py --tracks all --trajectories 5000 --noise 0.10 --max-drugs 2 --max-steps 100000 --max-restarts 100
pause
goto menu

:run_opt7
"%PYTHON_EXE%" run_oncology_master.py
pause
goto menu

:run_opt8
"%PYTHON_EXE%" flyfly_oncology\fly_analysis.py --latest
pause
goto menu

:run_opt9
"%PYTHON_EXE%" flyfly_oncology\study_runners\reset_batch.py
pause
goto menu
