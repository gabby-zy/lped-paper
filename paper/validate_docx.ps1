param(
    [string]$Docx = 'main.docx',
    [int]$Max = 60
)
# Validates the Word version against the Office Open XML schemas with Microsoft's Open XML SDK
# (build\tools\openxml, DocumentFormat.OpenXml 2.20.0). This is the check that replaces "open it in
# Word" on a PC without Word: it reports elements or attributes that the file format does not allow.
# Run from the paper\ folder in a NEW PowerShell process (the SDK assembly stays loaded):
#   powershell -NoProfile -ExecutionPolicy Bypass -File .\validate_docx.ps1
$ErrorActionPreference = 'Stop'
$dll = 'C:\Users\AMD\Desktop\paper\build\tools\openxml\lib\net46\DocumentFormat.OpenXml.dll'
Add-Type -AssemblyName WindowsBase
Add-Type -Path $dll
$path = (Resolve-Path -LiteralPath $Docx).Path
$doc = [DocumentFormat.OpenXml.Packaging.WordprocessingDocument]::Open($path, $false)
try {
    foreach ($ver in 'Office2010', 'Office2016') {
        $validator = New-Object DocumentFormat.OpenXml.Validation.OpenXmlValidator([DocumentFormat.OpenXml.FileFormatVersions]::$ver)
        $errors = @($validator.Validate($doc))
        "schema $ver : $($errors.Count) problem(s)"
        $errors | Group-Object { $_.Part.Uri.ToString() + ' | ' + $_.Id } | Sort-Object Count -Descending | Select-Object -First 12 | ForEach-Object { "  x$($_.Count)  $($_.Name)" }
        $errors | Select-Object -First $Max | ForEach-Object {
            $xp = $_.Path.XPath; if ($xp.Length -gt 110) { $xp = '...' + $xp.Substring($xp.Length - 110) }
            "  [$($_.Part.Uri)] $($_.Description)"
            "      at $xp"
        }
    }
}
finally { $doc.Dispose() }
