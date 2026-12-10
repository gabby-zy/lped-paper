[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

function Get-Json([string]$Url) {
    for ($try = 0; $try -lt 3; $try++) {
        try { return Invoke-RestMethod -Uri $Url -TimeoutSec 60 }
        catch { $msg = $_.Exception.Message; Start-Sleep -Milliseconds 1500 }
    }
    Write-Output "ERR $msg :: $Url"
    return $null
}

# OpenAlex: compact listing. $Filter = text after "works?", without select/per-page.
function OA([string]$Query, [int]$PerPage = 50) {
    $url = "https://api.openalex.org/works?$Query&select=id,title,publication_date,cited_by_count,doi,primary_location&per-page=$PerPage&mailto=research@example.org"
    $res = Get-Json $url
    if ($res -is [string]) { $res; return }
    if (-not $res) { return }
    "count=$($res.meta.count)"
    foreach ($w in $res.results) {
        $src = $w.primary_location.source.display_name
        $id = $w.id -replace 'https://openalex.org/', ''
        $doi = $w.doi -replace 'https://doi.org/', ''
        "$($w.publication_date) | $id | c$($w.cited_by_count) | $($w.title) | $src | $doi"
    }
}

# arXiv API: compact listing sorted by submission date (newest first).
function AX([string]$Search, [int]$Max = 40) {
    $q = [uri]::EscapeDataString($Search)
    $url = "http://export.arxiv.org/api/query?search_query=$q&sortBy=submittedDate&sortOrder=descending&max_results=$Max"
    for ($try = 0; $try -lt 3; $try++) {
        try { $raw = (Invoke-WebRequest -Uri $url -TimeoutSec 90 -UseBasicParsing).Content; break }
        catch { $raw = $null; Start-Sleep -Seconds 4 }
    }
    if (-not $raw) { "ERR arXiv :: $Search"; return }
    $xml = [xml]$raw
    $total = $xml.feed.totalResults.'#text'
    "total=$total"
    foreach ($e in $xml.feed.entry) {
        $id = ($e.id -replace 'http://arxiv.org/abs/', '')
        $title = ($e.title -replace '\s+', ' ').Trim()
        $au = @($e.author | ForEach-Object { $_.name })
        $a1 = if ($au.Count -gt 3) { ($au[0..2] -join ', ') + ' +' + ($au.Count - 3) } else { $au -join ', ' }
        "$($e.published.Substring(0,10)) | $id | $title | $a1"
    }
}

# arXiv abstract of one id
function AXabs([string]$Id) {
    $url = "http://export.arxiv.org/api/query?id_list=$Id"
    try { $raw = (Invoke-WebRequest -Uri $url -TimeoutSec 90 -UseBasicParsing).Content } catch { "ERR $Id"; return }
    $xml = [xml]$raw
    $e = $xml.feed.entry
    "ID: $Id  ($($e.published.Substring(0,10)))"
    "TITLE: " + (($e.title -replace '\s+', ' ').Trim())
    "AUTHORS: " + ((@($e.author | ForEach-Object { $_.name })) -join ', ')
    "ABSTRACT: " + (($e.summary -replace '\s+', ' ').Trim())
    ""
}

# OpenAlex abstract of one work id (JavaScriptSerializer: keys differing only by case break ConvertFrom-Json in PS 5.1)
function OAabs([string]$Id) {
    Add-Type -AssemblyName System.Web.Extensions
    try { $raw = (Invoke-WebRequest -Uri "https://api.openalex.org/works/$Id" -TimeoutSec 60 -UseBasicParsing).Content } catch { "ERR $Id $($_.Exception.Message)"; return }
    $ser = New-Object System.Web.Script.Serialization.JavaScriptSerializer
    $ser.MaxJsonLength = 64MB
    $w = $ser.DeserializeObject($raw)
    "ID: $Id ($($w['publication_date'])) c$($w['cited_by_count'])"
    "TITLE: $($w['title'])"
    "AUTHORS: " + ((@($w['authorships'] | ForEach-Object { $_['author']['display_name'] })) -join ', ')
    "INST: " + ((@($w['authorships'] | ForEach-Object { $_['institutions'] | ForEach-Object { $_['display_name'] } } | Select-Object -Unique)) -join '; ')
    "SOURCE: $($w['primary_location']['source']['display_name']) | $($w['doi'])"
    $inv = $w['abstract_inverted_index']
    if ($inv) {
        $pos = @{}
        foreach ($k in $inv.Keys) { foreach ($i in $inv[$k]) { $pos[[int]$i] = $k } }
        "ABSTRACT: " + ((($pos.Keys | Sort-Object) | ForEach-Object { $pos[$_] }) -join ' ')
    } else { "ABSTRACT: (none)" }
    ""
}
