# Crossref lookup of the AAAI version of Chang & Shahrampour (dynamic regret of strongly convex and smooth problems).
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
$q = [uri]::EscapeDataString('On Online Optimization: Dynamic Regret Analysis of Strongly Convex and Smooth Problems Chang Shahrampour')
try {
    $r = Invoke-RestMethod -Uri "https://api.crossref.org/works?query.bibliographic=$q&rows=5" -TimeoutSec 60 -Headers @{ 'User-Agent' = 'lit-check/1.0 (mailto:none@example.com)' }
    foreach ($it in $r.message.items) {
        $au = ($it.author | ForEach-Object { "$($_.family) $($_.given)" }) -join '; '
        $dp = ($it.issued.'date-parts' | ForEach-Object { $_ -join '-' }) -join ','
        "{0} | {1} | {2} | {3} | vol {4} issue {5} pages {6} | {7} | {8}" -f $it.DOI, ($it.title -join ' '), $au, ($it.'container-title' -join ' '), $it.volume, $it.issue, $it.page, $dp, $it.type
    }
} catch { "ERROR: $($_.Exception.Message)" }
