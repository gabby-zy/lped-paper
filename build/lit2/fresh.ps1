# 2026-12-08 prior-art check, part 2: fresh keyword searches (arXiv) + abstracts + Semantic Scholar citation lists.
. "$PSScriptRoot\..\lit\oa.ps1"

function Q([string]$Label, [string]$Search, [int]$Max = 40) {
    "=== $Label :: $Search ==="
    AX $Search $Max
    Start-Sleep -Milliseconds 3200
}

function S2cites([string]$Label, [string]$PaperId) {
    "=== S2 CITING :: $Label ($PaperId) ==="
    $url = "https://api.semanticscholar.org/graph/v1/paper/$PaperId/citations?fields=title,year,publicationDate,externalIds,venue&limit=200"
    $res = $null
    for ($try = 0; $try -lt 4; $try++) {
        try { $res = Invoke-RestMethod -Uri $url -TimeoutSec 60; break } catch { $msg = $_.Exception.Message; Start-Sleep -Seconds 6 }
    }
    if (-not $res) { "ERR S2 $msg"; return }
    "count=$(@($res.data).Count)"
    foreach ($c in ($res.data | Sort-Object { $_.citingPaper.publicationDate } -Descending)) {
        $p = $c.citingPaper
        "$($p.publicationDate) | $($p.externalIds.ArXiv) | $($p.title) | $($p.venue)"
    }
    Start-Sleep -Seconds 3
}

Q 'C1 decentralized L2O (all)' 'abs:"learning to optimize" AND (abs:"gradient tracking" OR abs:"exact diffusion" OR abs:"decentralized optimization" OR abs:"distributed optimization" OR abs:"consensus optimization")' 60
Q 'C2 learned + DOO phrases' '(abs:learned OR abs:"learning-based" OR abs:neural OR abs:"data-driven") AND (abs:"online distributed optimization" OR abs:"distributed online optimization" OR abs:"time-varying distributed optimization" OR abs:"distributed time-varying optimization" OR abs:"decentralized online optimization" OR abs:"online decentralized optimization")' 50
Q 'C3 dynamic regret + decentralized + learning' 'abs:"dynamic regret" AND (abs:decentralized OR abs:distributed) AND (abs:"neural network" OR abs:"meta-learning" OR abs:"learning to optimize" OR abs:"learned" OR abs:"data-driven")' 40
Q 'C4 L2O with guarantees (recent)' 'abs:"learning to optimize" AND (abs:guarantee OR abs:guarantees OR abs:certified OR abs:safeguard OR abs:safeguarded)' 50
Q 'C5 learned metric/preconditioner + online/tracking' '(abs:"variable metric" OR abs:preconditioner OR abs:preconditioning OR abs:preconditioners) AND (abs:learned OR abs:"learning to optimize") AND (abs:"online optimization" OR abs:"time-varying" OR abs:tracking OR abs:"online convex")' 40
Q 'C6 online L2O + multi-agent' 'abs:online AND abs:"learning to optimize" AND (abs:"multi-agent" OR abs:networked OR abs:consensus)' 30
Q 'C7 meta-optimization regret' 'abs:"meta-optimization" AND abs:regret' 30
Q 'C8 learned step size + DOO' '(abs:"step size" OR abs:stepsize OR abs:"step-size" OR abs:"step sizes" OR abs:stepsizes OR abs:hyperparameter) AND (abs:learned OR abs:"reinforcement learning" OR abs:"meta-learning" OR abs:"neural network") AND (abs:"distributed online" OR abs:"decentralized online" OR abs:"online distributed" OR abs:"online decentralized")' 40
Q 'C9 unrolled/unfolded + decentralized' '(abs:unrolled OR abs:unrolling OR abs:unfolded OR abs:unfolding) AND (abs:"decentralized optimization" OR abs:"distributed optimization")' 50
Q 'C10 L2O + tracking/time-varying' '(abs:"learning to optimize" OR abs:"learned optimizer" OR abs:"learned optimizers") AND (abs:"time-varying optimization" OR abs:"time-varying cost" OR abs:"time-varying costs" OR abs:"online optimization" OR abs:"online convex optimization")' 50
Q 'C11 title: learning to .. distributed .. online' 'ti:learning AND (ti:distributed OR ti:decentralized) AND (ti:online OR ti:"time-varying") AND ti:optimization' 60
Q 'C12 exact diffusion online/adaptive' 'abs:"exact diffusion" AND (abs:online OR abs:"time-varying" OR abs:tracking OR abs:learned OR abs:adaptive)' 30
Q 'C13 learned + SOCO/switching cost + decentralized (re-check)' '(abs:"switching cost" OR abs:"switching costs" OR abs:"smoothed online") AND (abs:decentralized OR abs:distributed OR abs:"multi-agent") AND (abs:learned OR abs:"learning-augmented" OR abs:"learning to optimize" OR abs:unrolling OR abs:"neural")' 40

foreach ($id in '2611.12544', '2610.22204', '2508.00775', '2601.07665', '2506.14263', '2605.06585') { AXabs $id; Start-Sleep -Milliseconds 3200 }
OAabs 'W7169097527'
OAabs 'W7116852822'

S2cites 'MiLoDo' 'arXiv:2410.01700'
S2cites 'LADO' 'arXiv:2306.10158'
S2cites 'ACORD' 'arXiv:2411.08355'
