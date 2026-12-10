@echo off
rem Builds every code\exp_*.cpp and code\tool_*.cpp into build\ with MSVC (run from the paper folder: build.bat).
rem Optional argument: a file name filter, e.g. "build.bat dol" builds only code\exp_dol*.cpp.
call "C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools\VC\Auxiliary\Build\vcvars64.bat" >nul
if not exist build mkdir build
if "%1"=="" (
    for %%f in (code\exp_*.cpp code\tool_*.cpp) do (
        cl /nologo /O2 /openmp /EHsc /std:c++17 /W3 /Fe:build\%%~nf.exe /Fo:build\ %%f || exit /b 1
    )
) else (
    for %%f in (code\exp_%1*.cpp code\tool_%1*.cpp) do (
        cl /nologo /O2 /openmp /EHsc /std:c++17 /W3 /Fe:build\%%~nf.exe /Fo:build\ %%f || exit /b 1
    )
)
