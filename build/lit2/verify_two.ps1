# Verifies the bibliographic data of two more neighbouring papers (Crossref + arXiv API).
$ErrorActionPreference = 'Continue'
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
function Show($label, $u) {
    "== $label"
    try {
        $r = Invoke-RestMethod -Uri $u -TimeoutSec 40 -Headers @{ 'User-Agent' = 'lit-check/1.0 (mailto:none@example.com)' }
        $r
    } catch { "ERROR: $($_.Exception.Message)" }
}
$q = [uri]::EscapeDataString('On Online Optimization: Dynamic Regret Analysis of Strongly Convex and Smooth Problems Chang Shahrampour')
$r = Show 'crossref query' "https://api.crossref.org/works?query.bibliographic=$q&rows=4&select=DOI,title,author,container-title,volume,issue,page,issued,type"
if ($r.message) {
    foreach ($it in $r.message.items) {
        $au = ($it.author | ForEach-Object { "$($_.family) $($_.given)" }) -join '; '
        "{0} | {1} | {2} | {3} | vol {4} issue {5} pages {6} | {7} | {8}" -f $it.DOI, ($it.title -join ' '), $au, ($it.'container-title' -join ' '), $it.volume, $it.issue, $it.page, (($it.issued.'date-parts' | ForEach-Object { $_ -join '-' }) -join ','), $it.type
    }
}
foreach ($id in '2610.22204', '2006.03912') {
    "== arXiv $id"
    try {
        $x = Invoke-WebRequest -Uri "http://export.arxiv.org/api/query?id_list=$id" -TimeoutSec 40 -UseBasicParsing
        $xml = [xml]$x.Content
        $e = $xml.feed.entry
        "title: " + (($e.title -replace '\s+', ' ').Trim())
        "authors: " + (($e.author | ForEach-Object { $_.name }) -join '; ')
        "published: $($e.published)  updated: $($e.updated)"
        "journal_ref: $($e.journal_ref.'#text')  doi: $($e.doi.'#text')"
    } catch { "ERROR: $($_.Exception.Message)" }
    Start-Sleep -Milliseconds 3200
}
