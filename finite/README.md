# Exact upper tail through one billion

[Read the proof](finite.pdf) · [LaTeX source](finite.tex) · [All 53 rational values](ranked.txt)

For each integer $n$ let $D(n)$ be the largest shifted coprime sum minus the sum of the reciprocals of the primes strictly below $n$. Exactly 53 integers in $7\le n\le10^9$ have $D(n)\ge9/10$. The last is 7644. The first three in descending order of value are 204, 10 and 84. On $2\le n\le10^9$ equality with the sharp upper bound 1 occurs precisely at 2, 3, 4 and 6.

The full interval is a computer-assisted result. The programs use integer comparisons and outward rounding. Decimal columns are for reading only. No extrapolation to all integers is justified.

## Reproduce the full calculation

From this directory, with C++17 and Python 3.10 or later, use a fresh working copy and keep the output filenames separate from the published logs. For example, on a POSIX shell with GCC the commands are

```sh
g++ -std=c++17 -O3 scan.cpp -o scan
./scan 1000000000 my_flags.txt > my_summary.txt
python3 -I -S crosscheck.py my_summary.txt my_flags.txt
./scan 1000000 my_trace.txt --trace > my_prefix.txt
python3 -I -S ranked.py my_trace.txt my_summary.txt > my_ranked.txt
diff -u ranked.txt my_ranked.txt
```

The measured run used Microsoft Visual C++ on 64-bit Windows. In a developer PowerShell with Python 3.10+ and PowerShell 7.4+ use

```powershell
cl.exe /nologo /std:c++17 /EHsc /O2 /W4 /Fe:scan.exe scan.cpp
.\scan.exe 1000000000 my_flags.txt > my_summary.txt
python -I -S crosscheck.py my_summary.txt my_flags.txt
.\scan.exe 1000000 my_trace.txt --trace > my_prefix.txt
python -I -S ranked.py my_trace.txt my_summary.txt > my_ranked.txt
Compare-Object (Get-Content ranked.txt) (Get-Content my_ranked.txt) -SyncWindow 0
```

Each command should exit successfully. The final comparison should be silent. The first sweep took about 394 seconds on the original machine. Allow several minutes for the Python step, a few hundred MB of RAM and approximately 50 MB for the trace. The trace is generated locally. Avoid using trace mode on the billion-row run.

- [scan.cpp](scan.cpp) sums the most recent occurrence of each least prime factor. The integer chord interpolation makes the second differences sparse. It emits per-decade **upper** maxima in [summary1b.txt](summary1b.txt). The top bound from one million through one billion has numerator 505632952267996438 over $2^{59}$.
- [ranked.py](ranked.py) checks the prefix trace against the summary. Of 2547 rows that could reach 9/10, 1729 remain after a prime-price cover. The rest of the computation uses disjoint prime supports. It requires equality of a witnessed lower value and an upper bound whenever an exact value is needed.
- The separate [191-row file](flags1b.txt) uses a threshold just below 0.9694. It does **not** drive the 9/10 computation. [crosscheck.py](crosscheck.py) checks its SHA-256 after LF normalization, checks consistency against the per-decade records, and counts primes independently on the distinct quotient values. This short check cannot establish that the C++ scan skipped no input. Rerun the sweep for that.

Build the paper with `tectonic -X compile finite.tex`. The current date or engine version can affect PDF bytes.

## Additional checks

For a small direct comparison, using the executable above, run

```sh
./scan 131800 short_trace.txt --trace
python3 -I -S trace_check.py short_trace.txt 131800
```

The expected result is 1975 directly summed upper bounds and every prime baseline matching. For a separate optimization check,

```sh
python3 -I -S recheck/exact.py
```

starts from an independently derived list of 54 candidates and compares the optimal rational values with the table and manuscript. It rejects 2934. This uses trial division and exchange arguments with an explicit exclusion branch. It does not assume optimality of greedy selection.

To regenerate those 54 candidates and test the four larger entries of the table, run `pwsh -NoProfile -File recheck/rebuild.ps1` with PowerShell 7.3+ and .NET 7+ and a Python command named `python`. The script writes its intermediate data to a new temporary directory and prints the path. [Independent.cs](recheck/Independent.cs) uses a linear sieve and counts and first moments of primes in disjoint intervals for every input through one million. [Clusters.cs](recheck/Clusters.cs) then groups mixed supports by conflict with disjoint centres. Without any one centre the contribution from its group is bounded by the sum of the highest gains per prime of that centre. This leaves 54 possible rows. The larger checks directly evaluate the four published sample points and count primes with a separate segmented sieve. They do not reconstruct all maxima in the larger interval.

## Earlier work

The [July working report](https://erdosproblemaday.com/report/1210) develops support compression. See [backlands420](https://erdosproblemaday.com/submission/72xnjh) and [Nicolas Fernando Martini](https://erdosproblemaday.com/submission/x65jbv) for earlier finite computations and recognition of the high value at 204. The least-factor upper bound is in [Eric Li, Section 7](https://arxiv.org/abs/2606.17955v2).
