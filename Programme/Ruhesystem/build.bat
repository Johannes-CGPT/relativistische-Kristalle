@echo off
rem Baut RF_solver.exe mit dem MinGW-GCC aus D:\MinGW
set PATH=D:\MinGW\mingw64\bin;%PATH%
cd /d "%~dp0"
g++ -std=c++17 -O3 -march=native -fopenmp -Wall -Wextra -o RF_solver.exe RF_solver.cxx rf_tools.cxx -static
if errorlevel 1 (echo Build fehlgeschlagen & exit /b 1)
echo RF_solver.exe gebaut.
