# Output isolation shared by the legacy finite PowerShell diagnostics.
function New-ExperimentRunDirectory {
    param([string]$Root, [string]$Label, [string]$OutputDir)
    if ([string]::IsNullOrWhiteSpace($OutputDir)) {
        $parent = Join-Path $Root "runs"
        [IO.Directory]::CreateDirectory($parent) | Out-Null
        $OutputDir = Join-Path $parent ($Label + "-" + [Guid]::NewGuid().ToString("N"))
    }
    $path = [IO.Path]::GetFullPath($OutputDir)
    if (Test-Path -LiteralPath $path) { throw "Refusing existing output directory: $path" }
    New-Item -ItemType Directory -Path $path -ErrorAction Stop | Out-Null
    return $path
}

function Write-NewTextFile {
    param([string]$Path, [string]$Text)
    $stream = [IO.File]::Open($Path, [IO.FileMode]::CreateNew, [IO.FileAccess]::Write)
    $writer = [IO.StreamWriter]::new($stream, [Text.UTF8Encoding]::new($false))
    try { $writer.WriteLine($Text) } finally { $writer.Dispose() }
}
