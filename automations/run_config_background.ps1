# Dot-source this file from PowerShell to define run-config:
#   . .\automations\run_config_background.ps1
#   run-config 101

$script:RunConfigRepositoryRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path

function run-config {
  [CmdletBinding()]
  param(
    [Parameter(Mandatory = $true, Position = 0)]
    [ValidateRange(101, 277)]
    [int]$Number
  )

  $repoRoot = $script:RunConfigRepositoryRoot
  $configRelative = "config/assignments_101_ROTS/config-{0:D3}.dcf" -f $Number
  $configPath = Join-Path $repoRoot $configRelative
  if (-not (Test-Path -LiteralPath $configPath -PathType Leaf)) {
    throw "Config file not found: $configPath"
  }

  $logDirectory = Join-Path $repoRoot "results/assignments_101_ROTS/run-logs"
  New-Item -ItemType Directory -Path $logDirectory -Force | Out-Null
  $stdoutPath = Join-Path $logDirectory ("config-{0:D3}.stdout.log" -f $Number)
  $stderrPath = Join-Path $logDirectory ("config-{0:D3}.stderr.log" -f $Number)

  $rscript = Get-Command "Rscript.exe" -ErrorAction SilentlyContinue
  if (-not $rscript) { $rscript = Get-Command "Rscript" -ErrorAction SilentlyContinue }

  if ($rscript) {
    $executable = $rscript.Source
    $arguments = @(
      "--vanilla",
      "scripts/simulation_pipeline/run_machine.R",
      "--config",
      $configRelative
    )
  } else {
    $rig = Get-Command "rig.exe" -ErrorAction SilentlyContinue
    if (-not $rig) { $rig = Get-Command "rig" -ErrorAction SilentlyContinue }
    if (-not $rig) {
      throw "Neither Rscript nor rig was found on PATH. Run automations/setup_windows_rots.ps1 first."
    }
    $executable = $rig.Source
    $arguments = @(
      "run", "-r", "4.3.3", "--rscript",
      "--vanilla",
      "scripts/simulation_pipeline/run_machine.R",
      "--config",
      $configRelative
    )
  }

  $process = Start-Process `
    -FilePath $executable `
    -ArgumentList $arguments `
    -WorkingDirectory $repoRoot `
    -RedirectStandardOutput $stdoutPath `
    -RedirectStandardError $stderrPath `
    -PassThru

  [pscustomobject]@{
    Config = $Number
    ProcessId = $process.Id
    StdoutLog = $stdoutPath
    StderrLog = $stderrPath
  }
}
