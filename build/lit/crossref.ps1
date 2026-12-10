[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
# Looks up bibliographic data on Crossref by title. Output: one block per query.
$queries = @(
    'A Convergence-Motivated Learning-to-Optimize Framework for Decentralized Optimization',
    'Learning-Augmented Decentralized Online Convex Optimization in Networks',
    'Autoscaling via Online Optimization With Switching Cost Constraints',
    'A survey on distributed online optimization and online games',
    'Distributed Online Optimization in Dynamic Environments Using Mirror Descent',
    'GTAdam: Gradient Tracking With Adaptive Momentum for Distributed Online Optimization',
    'Optimized Gradient Tracking for Decentralized Online Learning',
    'Exact Diffusion for Distributed Optimization and Learning Part I: Algorithm Development',
    'A Decentralized Proximal-Gradient Method With Network Independent Step-Sizes and Separated Convergence Rates',
    'EXTRA: An Exact First-Order Algorithm for Decentralized Consensus Optimization',
    'Achieving Geometric Convergence for Distributed Optimization Over Time-Varying Graphs',
    'Learning to Optimize: A Primer and A Benchmark',
    'Expert-Calibrated Learning for Online Optimization with Switching Costs',
    'Learning-Assisted Algorithm Unrolling for Online Optimization with Budget Constraints',
    'Safeguarded Learned Convex Optimization',
    'A Convergence-Guaranteed Learning-to-Optimize Method for Distributed LASSO',
    'Time-Varying Convex Optimization: Time-Structured Algorithms and Applications',
    'Online optimization in dynamic environments: Improved regret rates for strongly convex problems',
    'Completely Derandomized Self-Adaptation in Evolution Strategies',
    'DynamoLLM: Designing LLM Inference Clusters for Performance and Energy Efficiency',
    'On the Influence of Bias-Correction on Distributed Stochastic Optimization',
    'Decentralized Proximal Gradient Algorithms With Linear Convergence Rates',
    'Learning Fast Approximations of Sparse Coding',
    'Online Learning With Inexact Proximal Online Gradient Descent Algorithms',
    'Distributed Online Optimization with Switching Costs'
)
foreach ($q in $queries) {
    $u = 'https://api.crossref.org/works?rows=2&query.bibliographic=' + [uri]::EscapeDataString($q) + '&select=DOI,title,author,container-title,volume,issue,page,published,type,article-number&mailto=research@example.org'
    try {
        $r = Invoke-RestMethod -Uri $u -TimeoutSec 60
        "== $q"
        foreach ($it in $r.message.items) {
            $au = (@($it.author | ForEach-Object { "$($_.family) $($_.given)" })) -join '; '
            $yr = $it.published.'date-parts'[0] -join '-'
            "   $($it.title[0]) | $($it.'container-title'[0]) | vol $($it.volume) no $($it.issue) pp $($it.page) art $($it.'article-number') | $yr | $($it.type) | $($it.DOI)"
            "      $au"
        }
    } catch { "== $q : ERROR $($_.Exception.Message)" }
    Start-Sleep -Milliseconds 300
}
