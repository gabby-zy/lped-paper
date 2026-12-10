# 2026-12-08 prior-art check, part 1: who cites the anchor papers (OpenAlex). Read-only use of ..\lit\oa.ps1 helpers.
. "$PSScriptRoot\..\lit\oa.ps1"

function Find-Id([string]$Title) {
    $t = [uri]::EscapeDataString($Title)
    $res = Get-Json "https://api.openalex.org/works?filter=title.search:$t&select=id,title,publication_date,cited_by_count&per-page=10&mailto=research@example.org"
    $ids = @()
    foreach ($w in $res.results) {
        $id = $w.id -replace 'https://openalex.org/', ''
        "   found $id | $($w.publication_date) | c$($w.cited_by_count) | $($w.title)"
        $ids += $id
    }
    return ,$ids
}

function Citing([string]$Label, [string[]]$Titles, [string]$From = '2024-06-01') {
    "=== CITING :: $Label ==="
    $ids = @()
    foreach ($t in $Titles) {
        $out = Find-Id $t
        foreach ($o in $out) { if ($o -is [string] -and $o.StartsWith('   found')) { $o } elseif ($o -is [array]) { $ids += $o } elseif ($o -match '^W\d+$') { $ids += $o } }
    }
    $ids = $ids | Select-Object -Unique
    if (-not $ids) { "   (no id)"; return }
    $f = 'cites:' + ($ids -join '|') + ",from_publication_date:$From"
    OA "filter=$f&sort=publication_date:desc" 200
}

Citing 'MiLoDo' @('Convergence-Motivated Learning-to-Optimize Framework for Decentralized Optimization', 'Mathematics-Inspired Learning-to-Optimize Framework for Decentralized Optimization') '2024-01-01'
Citing 'LADO' @('Learning-Augmented Decentralized Online Convex Optimization in Networks') '2023-01-01'
Citing 'ACORD' @('Optimal Decentralized Smoothed Online Convex Optimization', 'Communication Efficient Decentralization for Smoothed Online Convex Optimization') '2024-01-01'
Citing 'GTAdam' @('GTAdam: Gradient Tracking with Adaptive Momentum for Distributed Online Optimization') '2025-01-01'
Citing 'Optimized GT (Sharma-Rajawat)' @('Optimized Gradient Tracking for Decentralized Online Learning') '2024-01-01'
Citing 'Safeguarded L2O' @('Safeguarded Learned Convex Optimization') '2025-06-01'
Citing 'EC-L2O' @('Expert-Calibrated Learning for Online Optimization with Switching Costs') '2025-01-01'
Citing 'LAAU' @('Learning-Assisted Algorithm Unrolling for Online Optimization with Budget Constraints') '2024-01-01'
Citing 'Wang et al. adaptive stepsizes GT' @('Adaptive Stepsizes With Certified Convergence in Distributed Gradient Tracking With Quadratic Costs') '2026-01-01'
Citing 'Shi-Tan autoscaling' @('Autoscaling via Online Optimization With Switching Cost Constraints') '2024-01-01'
Citing 'Math-inspired L2O (Liu et al.)' @('Towards Constituting Mathematical Structures for Learning to Optimize') '2025-06-01'
