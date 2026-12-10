# 2026-12-08 prior-art check, part 3: OpenAlex title+abstract searches (journals incl. Chinese ones), new keyword angles.
. "$PSScriptRoot\..\lit\oa.ps1"

function OAs([string]$Label, [string]$Terms, [string]$From = '2023-01-01', [int]$N = 25) {
    "=== $Label :: $Terms ==="
    $t = [uri]::EscapeDataString($Terms)
    OA "filter=title_and_abstract.search:$t,from_publication_date:$From&sort=publication_date:desc" $N
}

OAs 'R1' '"distributed online optimization" AND (learned OR "learning-based" OR "neural network" OR "data-driven" OR "meta-learning")'
OAs 'R2' '"distributed online convex optimization" AND (learned OR "learning-based" OR "neural network" OR "data-driven" OR "meta-learning" OR "learning-augmented")'
OAs 'R3' '("online distributed optimization" OR "decentralized online optimization" OR "decentralized online convex optimization") AND (learned OR "learning-based" OR "neural network" OR "data-driven" OR "meta-learning" OR "learning-augmented")'
OAs 'R4' '("learning to optimize" OR "learn to optimize" OR L2O OR "learned optimizer") AND (decentralized OR distributed) AND (online OR "time-varying" OR streaming OR tracking)'
OAs 'R5' '("learning to optimize" OR "learn to optimize" OR L2O) AND ("gradient tracking" OR "exact diffusion" OR "decentralized optimization" OR "distributed optimization" OR "consensus optimization")' '2022-01-01' 40
OAs 'R6' '("learned preconditioner" OR "learned preconditioning" OR "learned step size" OR "learned step sizes" OR "learned stepsize" OR "learned stepsizes" OR "learned variable metric") AND (online OR "time-varying" OR distributed OR decentralized)'
OAs 'R7' '("time-varying optimization" OR "time-varying convex optimization" OR "online convex optimization") AND ("learning to optimize" OR "deep unfolding" OR unrolling OR "learned optimizer" OR "meta-learned")'
OAs 'R8' '("dynamic regret") AND (distributed OR decentralized) AND ("neural network" OR learned OR "meta-learning" OR "reinforcement learning") AND ("step size" OR stepsize OR "step-size" OR preconditioner OR "learning rate")'
OAs 'R9' '(safeguard OR safeguarded OR certified) AND ("learning to optimize" OR "learned optimizer") AND (distributed OR decentralized OR online OR "time-varying")'
OAs 'R10' '("smoothed online convex optimization" OR "switching cost" OR "switching costs") AND (decentralized OR distributed OR networked OR "multi-agent") AND ("learning to optimize" OR unrolling OR "learned" OR "learning-augmented") AND online' '2024-01-01'

"=== R11 :: Chinese titles ==="
# Chinese keywords are built from code points: PowerShell 5.1 reads a BOM-less script as GBK.
$zh = [ordered]@{
    'fenbushi zaixian youhua'    = 0x5206, 0x5E03, 0x5F0F, 0x5728, 0x7EBF, 0x4F18, 0x5316
    'fenbushi zaixian tu youhua' = 0x5206, 0x5E03, 0x5F0F, 0x5728, 0x7EBF, 0x51F8, 0x4F18, 0x5316
    'xuexi youhua'               = 0x5B66, 0x4E60, 0x4F18, 0x5316
    'dongtai yihan'              = 0x52A8, 0x6001, 0x9057, 0x61BE
}
foreach ($k in $zh.Keys) {
    "--- $k"
    $kw = -join ($zh[$k] | ForEach-Object { [char]$_ })
    $t = [uri]::EscapeDataString($kw)
    OA "filter=title.search:$t,from_publication_date:2022-01-01&sort=publication_date:desc" 25
}
