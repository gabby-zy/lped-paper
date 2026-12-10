[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
# Looks up bibliographic data on OpenAlex by title search. Output: best matches per query.
$queries = @(
    'Convergence-Motivated Learning-to-Optimize Framework for Decentralized Optimization',
    'Learning-Augmented Decentralized Online Convex Optimization in Networks',
    'Autoscaling via Online Optimization With Switching Cost Constraints',
    'survey on distributed online optimization and online games',
    'Distributed Online Optimization in Dynamic Environments Using Mirror Descent',
    'Optimized Gradient Tracking for Decentralized Online Learning',
    'Exact Diffusion for Distributed Optimization and Learning Part I Algorithm Development',
    'Decentralized Proximal-Gradient Method With Network Independent Step-Sizes and Separated Convergence Rates',
    'EXTRA: An Exact First-Order Algorithm for Decentralized Consensus Optimization',
    'Achieving Geometric Convergence for Distributed Optimization Over Time-Varying Graphs',
    'Learning to Optimize: A Primer and A Benchmark',
    'Expert-Calibrated Learning for Online Optimization with Switching Costs',
    'Time-Varying Convex Optimization: Time-Structured Algorithms and Applications',
    'Online optimization in dynamic environments: Improved regret rates for strongly convex problems',
    'Completely Derandomized Self-Adaptation in Evolution Strategies',
    'DynamoLLM: Designing LLM Inference Clusters for Performance and Energy Efficiency',
    'On the Influence of Bias-Correction on Distributed Stochastic Optimization',
    'Learning Fast Approximations of Sparse Coding',
    'Online Learning With Inexact Proximal Online Gradient Descent Algorithms',
    'Learning to learn by gradient descent by gradient descent',
    'Adaptive Stepsizes With Certified Convergence in Distributed Gradient Tracking With Quadratic Costs',
    'Distributed Online Optimization with Switching Costs',
    'Learning to accelerate distributed ADMM using graph neural networks',
    'Cooperative Learning of Shared Latent Dynamics for Distributed Online Optimization'
)
foreach ($q in $queries) {
    $u = 'https://api.openalex.org/works?per-page=4&filter=title.search:' + [uri]::EscapeDataString($q) + '&select=id,title,publication_year,publication_date,biblio,doi,primary_location,authorships,type&mailto=research@example.org'
    try {
        $r = Invoke-RestMethod -Uri $u -TimeoutSec 60
        "== $q  (hits $($r.meta.count))"
        foreach ($it in $r.results) {
            $au = (@($it.authorships | ForEach-Object { $_.author.display_name })) -join '; '
            "   $($it.title) | $($it.primary_location.source.display_name) | vol $($it.biblio.volume) no $($it.biblio.issue) pp $($it.biblio.first_page)-$($it.biblio.last_page) | $($it.publication_date) | $($it.type) | $($it.doi)"
            "      $au"
        }
    } catch { "== $q : ERROR $($_.Exception.Message)" }
    Start-Sleep -Milliseconds 400
}
