# Palomar Now video build (Windows).
#   .\video\build.ps1            render video/render/palomar_now.mp4 (1080p30)
#   .\video\build.ps1 -CheckOnly parse script + write subtitles.srt only
#   .\video\build.ps1 -Workers 4
# Narration: video/scenes/narrate.py writes narration.wav (local text-to-speech) and the scene lengths.
param([switch]$CheckOnly, [int]$Workers = 8)
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $PSScriptRoot
$py = Join-Path $root '.venv\Scripts\python.exe'
if (-not (Test-Path $py)) { throw "venv python not found: $py" }
$env:PATH = "C:\Users\james\AppData\Local\Microsoft\WinGet\Links;$env:PATH"
if ($CheckOnly) { & $py (Join-Path $PSScriptRoot 'scenes\build.py') --check-only }
else { & $py (Join-Path $PSScriptRoot 'scenes\build.py') --workers $Workers }
if ($LASTEXITCODE -ne 0) { throw "build failed ($LASTEXITCODE)" }
