<#
run_batch.ps1 - 小规模批量复现：把多个 FASTA 合并成一次运行

为什么要合并：DIAMOND 每次运行都要把 1.38 GB 库读进内存（约 86 秒），
这是固定开销。跑 5 条 contig 分 5 次 = 5×86 秒；合并成 1 次 = 86 秒。

用法：
  # 只跑模型（跳过 DIAMOND，几十秒，适合算力/时间紧张）
  .\run_batch.ps1 -Fasta a.fasta,b.fasta -SkipDiamond

  # 完整流程（含同源过滤）
  .\run_batch.ps1 -Fasta a.fasta,b.fasta

  # 目录下所有 fasta
  .\run_batch.ps1 -FastaDir G:\研究生进组\小样本

  # 只看会合并成什么，不执行
  .\run_batch.ps1 -Fasta a.fasta,b.fasta -DryRun
#>

param(
    [string[]]$Fasta = @(),
    [string]$FastaDir = '',
    [string]$Diamond = 'C:\tools\diamond2118\diamond.exe',
    [int]$Threads = 4,
    [switch]$SkipDiamond,
    [switch]$FixedORF,
    [switch]$DryRun
)

$ErrorActionPreference = 'Stop'
$PY   = 'C:\Python310e\python.exe'
$REPO = Join-Path $PSScriptRoot 'deepSep-main代码'
$env:PYTHONIOENCODING = 'utf-8'
[Console]::OutputEncoding = [System.Text.Encoding]::UTF8

# ---------- 收集输入 ----------
if ($FastaDir) {
    $Fasta += (Get-ChildItem $FastaDir -Filter *.fasta -File | ForEach-Object { $_.FullName })
    $Fasta += (Get-ChildItem $FastaDir -Filter *.fa    -File | ForEach-Object { $_.FullName })
    $Fasta += (Get-ChildItem $FastaDir -Filter *.fna   -File | ForEach-Object { $_.FullName })
}
$Fasta = $Fasta | Where-Object { $_ } | Select-Object -Unique
if (-not $Fasta -or $Fasta.Count -eq 0) {
    Write-Host '[X] 没有输入。用 -Fasta a.fasta,b.fasta 或 -FastaDir <目录>' -ForegroundColor Red
    exit 1
}

foreach ($f in $Fasta) {
    if (-not (Test-Path $f)) { Write-Host "[X] 找不到: $f" -ForegroundColor Red; exit 1 }
}

# ---------- 合并 ----------
$pool = Join-Path $PSScriptRoot 'small_batch.fasta'
$merged = New-Object System.Text.StringBuilder
$nrec = 0
foreach ($f in $Fasta) {
    foreach ($line in Get-Content $f) {
        if ($line.StartsWith('>')) {
            $nrec++
            [void]$merged.AppendLine($line)
        } else {
            [void]$merged.AppendLine($line.Trim())
        }
    }
}
Set-Content -Path $pool -Value $merged.ToString() -Encoding ascii

Write-Host ("输入文件 {0} 个，合并后记录 {1} 条 -> {2}" -f $Fasta.Count, $nrec, $pool) -ForegroundColor Cyan
if ($DryRun) {
    Write-Host '(-DryRun：已生成合并文件，未执行预测)'
    exit 0
}

# ---------- 执行 ----------
if ($FixedORF) { $env:DEEPSEP_FIXED_ORF = '1' } else { $env:DEEPSEP_FIXED_ORF = '0' }
if ($SkipDiamond) { $env:DEEPSEP_SKIP_DIAMOND = '1' } else { $env:DEEPSEP_SKIP_DIAMOND = '0' }

Write-Host ("模式: {0} | ORF 引擎: {1} | threads={2}" -f `
    $(if($SkipDiamond){'仅模型（跳过 DIAMOND）'}else{'完整流程（含同源过滤）'}), `
    $(if($FixedORF){'改进版'}else{'原版'}), $Threads)

$sw = [Diagnostics.Stopwatch]::StartNew()
Set-Location $REPO
& $PY prediction\main.py -sequence_file $pool -diamond_program_path $Diamond -threads $Threads
$code = $LASTEXITCODE
$sw.Stop()

$tmp = Join-Path $REPO 'prediction\tmp'
$fr  = Join-Path $tmp 'final_results.csv'
Write-Host ''
Write-Host ("总耗时 {0:N1} 秒，退出码 {1}" -f $sw.Elapsed.TotalSeconds, $code)

if (Test-Path (Join-Path $tmp 'dl_result.csv')) {
    $dl = @(Import-Csv (Join-Path $tmp 'dl_result.csv'))
    Write-Host ("候选总数 {0}，模型阳性 {1}" -f $dl.Count, ($dl | Where-Object pre_label -eq '1').Count)
}
if (Test-Path $fr) {
    $rows = @(Import-Csv $fr)
    Write-Host ("最终结果 {0} 条：" -f $rows.Count) -ForegroundColor Green
    $rows | Select-Object -First 20 | ForEach-Object { Write-Host ("  " + $_.header) }
    if ($rows.Count -gt 20) { Write-Host ("  ... 其余 {0} 条见文件" -f ($rows.Count - 20)) }
    Write-Host ""
    Write-Host "结果文件：$fr" -ForegroundColor Cyan
}
