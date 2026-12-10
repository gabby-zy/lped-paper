# Counts the Chinese abstract of paper\main.tex the way the journal counts (CJK characters and punctuation + number/Latin tokens).
$t = [IO.File]::ReadAllText('C:\Users\AMD\Desktop\paper\paper\main.tex', [Text.Encoding]::UTF8)
$m = [regex]::Match($t, '(?s)\\begin\{cnabstract\}\s*\\textbf\{[^}]*\}(.*?)\\end\{cnabstract\}')
$s = $m.Groups[1].Value.Trim() -replace '\\%', '%'
$cjk = [regex]::Matches($s, '[\u4e00-\u9fff]').Count
$punct = [regex]::Matches($s, '[\u3000-\u303f\uff00-\uffef]').Count
$tok = [regex]::Matches($s, '[A-Za-z0-9][A-Za-z0-9.\-%]*').Count
"Chinese abstract: Han $cjk + punctuation $punct + number/Latin tokens $tok = $($cjk + $punct + $tok)   (journal: 280-320)"
$e = [regex]::Match($t, '(?s)\\textbf\{Abstract:\}(.*?)\\end\{enabstract\}').Groups[1].Value
"English abstract: " + ([regex]::Matches($e, "[A-Za-z0-9][A-Za-z0-9'.\-%]*").Count) + " words"
$sym = [regex]::Matches($s, '[\$\\_^{}]').Count
"symbols left in the Chinese abstract ($ \ _ ^ { }): $sym"
