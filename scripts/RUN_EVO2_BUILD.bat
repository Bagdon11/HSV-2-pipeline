@echo off
REM One-click EVO 2 local bring-up: flash-attn build -> import check ->
REM evo2_1b_base weights -> smoke score on the ICP0 promoter.
REM Leave this window open until it prints "all stages complete".
REM Progress log: scripts\evo2_local.log
title EVO 2 build (leave open)
wsl -d Ubuntu -u root -- bash "/mnt/c/Users/steve/Projects/HSV-2 pipeline/scripts/run_evo2_local.sh"
echo.
echo Exit code: %ERRORLEVEL%  (see scripts\evo2_local.log)
pause
