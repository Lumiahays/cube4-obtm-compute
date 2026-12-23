"""Read equalities on stdin and emit a sorted, sufficient set of rewrites."""
import sys
from collections import Counter

rules = {}
for line in sys.stdin:
    lhs, rhs = line.rstrip("\n").split(" ")
    rules[lhs] = min(rhs, rules.get(lhs, rhs), key=lambda x: (len(x), x))
counts = Counter()
for w in sorted(rules, key=lambda x: (len(x), x)):
    if any(w[i:i+k] in rules for k in range(1, len(w)) for i in range(len(w)-k+1)):
        continue
    counts[len(w)] += 1
    print(w, rules[w])
print(counts, file=sys.stderr)
