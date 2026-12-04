$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
$env:A08_LOCAL = '1'
$env:A08_RUN_ID = 'windows_' + (Get-Date -Format 'yyyyMMdd_HHmmss') + '_' + $PID
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$r = 'C:\Program Files\R\R-4.5.3\bin\Rscript.exe'
$log = "logs/A_Analisis_SingleCell/08_comparacion_resoluciones/$env:A08_RUN_ID"
New-Item -ItemType Directory -Path $log -Force | Out-Null
Write-Host "RUN_ID=$env:A08_RUN_ID"
foreach ($stage in @('08a_comparar_resoluciones','08b_composicion','08c_estabilidad_marcadores')) {
  Write-Host "Ejecutando $stage"
  $ErrorActionPreference = 'Continue'
  & $r --vanilla "scripts/A_Analisis_SingleCell/$stage.R" > "$log/$stage.log" 2>&1
  $ErrorActionPreference = 'Stop'
  if ($LASTEXITCODE -ne 0) { throw "Fallo $stage. Revisar $log/$stage.log" }
  Get-Content "$log/$stage.log" -Tail 10
}
Write-Host "COMPLETADO: $env:A08_RUN_ID"
