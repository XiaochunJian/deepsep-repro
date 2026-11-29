<#
run_deepsep.ps1 - deep-Sep 本地预测启动器

用法：
  .\run_deepsep.ps1 -Fasta G:\研究生进组\real_test.fasta
  .\run_deepsep.ps1 -Fasta xxx.fasta -FixedORF          # 用改进版候选生成（多 Sec 不截断、负链坐标正确）
  .\run_deepsep.ps1 -Fasta xxx.fasta -Threads 16
  .\run_deepsep.ps1 -Check                              # 只体检，不跑预测
#>

param(
    [string]$Fasta = '',
    [string]$Diamond = 'C:\tools\diamond2118\diamond.exe',
    [int]$Threads = 8,
    [switch]$FixedORF,
    [switch]$Check
)

$ErrorActionPreference = 'Stop'
$PY   = 'C:\Python310e\python.exe'
$REPO = Join-Path $PSScriptRoot 'deepSep-main代码'
$env:PYTHONIOENCODING = 'utf-8'
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8

if (-not (Test-Path $PY))  { Write-Host "[X] python not found: $PY" -ForegroundColor Red; exit 1 }
if (-not (Test-Path $REPO)) { Write-Host "[X] repo not found: $REPO" -ForegroundColor Red; exit 1 }

if ($Check -or -not $Fasta) {
    & $PY (Join-Path $PSScriptRoot 'check_env.py')
    exit $LASTEXITCODE
}

if (-not (Test-Path $Fasta)) { Write-Host "[X] fasta not found: $Fasta" -ForegroundColor Red; exit 1 }
if (-not (Test-Path $Diamond)) { Write-Host "[!] diamond not found: $Diamond" -ForegroundColor Yellow }

if ($FixedORF) { $env:DEEPSEP_FIXED_ORF = '1' } else { $env:DEEPSEP_FIXED_ORF = '0' }

Write-Host "fasta   : $Fasta"
Write-Host "diamond : $Diamond  (threads=$Threads)"
Write-Host "ORF eng : $(if($FixedORF){'creat_ORF_fixed (改进版)'}else{'creat_ORF (原版)'})"
Write-Host ''

$sw = [Diagnostics.Stopwatch]::StartNew()
Set-Location $REPO
& $PY prediction\main.py -sequence_file $Fasta -diamond_program_path $Diamond -threads $Threads
$code = $LASTEXITCODE
$sw.Stop()

$tmp = Join-Path $REPO 'prediction\tmp'
$fr  = Join-Path $tmp 'final_results.csv'
Write-Host ''
Write-Host ("用时 {0:N1} 秒，退出码 {1}" -f $sw.Elapsed.TotalSeconds, $code)

if (Test-Path $fr) {
    $rows = @(Import-Csv $fr)
    Write-Host "最终结果：$($rows.Count) 个硒蛋白候选" -ForegroundColor Green
    foreach ($r in $rows) { Write-Host ("  " + $r.header) }
    Write-Host ''
    Write-Host "完整输出：$tmp" -ForegroundColor Cyan
    Write-Host "  dl_result.csv      模型全部候选打分"
    Write-Host "  final_results.csv  同源过滤后的最终答案"
} else {
    Write-Host '没有生成 final_results.csv，见上方报错或 tmp\final_results.txt'
}
