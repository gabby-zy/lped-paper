# 2026-12-08 prior-art check, part 4: adaptive-filtering / diffusion-LMS angle (variable step sizes over networks; learned adaptive filters).
. "$PSScriptRoot\..\lit\oa.ps1"

"=== F1 arXiv :: learned / meta adaptive filters over networks ==="
AX '(abs:"adaptive filter" OR abs:"adaptive filters" OR abs:"adaptive filtering" OR abs:"diffusion LMS" OR abs:"adaptive networks") AND (abs:"meta-learning" OR abs:"learned optimizer" OR abs:"learning to optimize" OR abs:"meta-learned" OR abs:unfolding OR abs:unrolling) AND (abs:distributed OR abs:decentralized OR abs:diffusion OR abs:"multi-agent")' 30
Start-Sleep -Milliseconds 3200
"=== F2 arXiv :: Meta-AF ==="
AXabs '2204.11942'
Start-Sleep -Milliseconds 3200

function OAt([string]$Label, [string]$Filter, [int]$N = 25) {
    "=== $Label :: $Filter ==="
    OA "filter=$Filter&sort=publication_date:desc" $N
}
$q1 = [uri]::EscapeDataString('"variable step-size" AND diffusion AND (LMS OR "least mean")')
OAt 'F3 OpenAlex title: variable step-size diffusion LMS' "title.search:$q1" 40
$q2 = [uri]::EscapeDataString('("diffusion LMS" OR "adaptive networks" OR "distributed adaptive filtering" OR "diffusion adaptation") AND ("meta-learning" OR "learning to optimize" OR "deep unfolding" OR "learned" OR "neural network") AND ("step size" OR "step-size" OR "step sizes" OR "step-sizes")')
OAt 'F4 OpenAlex: learned step size + diffusion adaptation' "title_and_abstract.search:$q2,from_publication_date:2019-01-01" 30
$q3 = [uri]::EscapeDataString('("meta-learning" OR "learned optimizer" OR "learning to optimize") AND ("adaptive filter" OR "adaptive filters" OR "adaptive filtering") AND (distributed OR decentralized OR network OR networks)')
OAt 'F5 OpenAlex: meta-learned adaptive filters + networks' "title_and_abstract.search:$q3,from_publication_date:2021-01-01" 30
