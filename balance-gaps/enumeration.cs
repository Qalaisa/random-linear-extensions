using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Threading.Tasks;

public static class SmallDefectAudit
{
    private enum EndpointMode { All, Stable, Rigid }

    private sealed class Job
    {
        public int A;
        public int[] Lower;
        public int[] Upper;
    }

    private sealed class Search
    {
        private readonly int m, a, b, stride, size, minEnd, maxEnd, minEndSum, maxAntichainEnds;
        private readonly long thresholdNum, thresholdDen;
        private readonly bool exact, filterRanks;
        private readonly EndpointMode endpointMode;
        private readonly int[] lower, upper, minBeforeA, maxBeforeA;
        private readonly bool[] legal;
        private readonly long[] forward, backward, prefix;
        private readonly long[] after, before, diagonal, cuts;
        public long Corridors, Endpoints, XPassed, Eligible, Equality, Below;
        public long BestNum = 1, BestDen = 2, BestReps;
        public string BestExample;

        public Search(int order, int minEnd, int maxEnd, int minEndSum, bool exact, EndpointMode endpointMode,
            int maxAntichainEnds, long thresholdNum, long thresholdDen, Job job)
        {
            m = order - 1;
            a = job.A;
            b = m - a;
            stride = b + 1;
            size = (a + 1) * stride;
            this.exact = exact;
            this.minEnd = minEnd;
            this.maxEnd = maxEnd;
            this.minEndSum = minEndSum;
            this.endpointMode = endpointMode;
            this.maxAntichainEnds = maxAntichainEnds;
            this.thresholdNum = thresholdNum;
            this.thresholdDen = thresholdDen;
            filterRanks = endpointMode != EndpointMode.All && minEnd >= 2;
            lower = new int[m + 1];
            upper = new int[m + 1];
            Array.Copy(job.Lower, lower, job.Lower.Length);
            Array.Copy(job.Upper, upper, job.Upper.Length);
            minBeforeA = new int[a + 1];
            maxBeforeA = new int[a + 1];
            legal = new bool[size];
            forward = new long[size];
            backward = new long[size];
            prefix = new long[size];
            after = new long[size];
            before = new long[size];
            diagonal = new long[a + 1];
            cuts = new long[a + 1];
        }

        public void Rows(int rank)
        {
            if (rank > m)
            {
                EvaluateCorridor();
                return;
            }
            int left = Math.Max(lower[rank - 1], rank - b);
            int right = Math.Min(lower[rank - 1] + 1, a);
            for (int l = left; l <= right; l++)
            {
                lower[rank] = l;
                int u0 = Math.Max(l, upper[rank - 1]);
                int u1 = Math.Min(upper[rank - 1] + 1, a);
                for (int u = u0; u <= u1; u++)
                {
                    if (filterRanks && !RigidRank(m, a, rank, l, u)) continue;
                    upper[rank] = u;
                    Rows(rank + 1);
                }
            }
        }

        // Lexicographic canonicalization under reversal and, when a=b, chain swap.
        private bool Canonical()
        {
            bool dual = false, swap = a != b, both = a != b;
            for (int r = 0; r <= m; r++)
            {
                int signature = lower[r] * stride + upper[r];
                if (!dual)
                {
                    int other = (a - upper[m - r]) * stride + a - lower[m - r];
                    if (signature > other) return false;
                    dual = signature < other;
                }
                if (!swap)
                {
                    int other = (r - upper[r]) * stride + r - lower[r];
                    if (signature > other) return false;
                    swap = signature < other;
                }
                if (!both)
                {
                    int other = (r - a + lower[m - r]) * stride + r - a + upper[m - r];
                    if (signature > other) return false;
                    both = signature < other;
                }
                if (dual && swap && both) break;
            }
            return true;
        }

        private void EvaluateCorridor()
        {
            if (!Canonical()) return;
            int firstCut = m, lastCut = 0;
            bool nonchain = false;
            for (int r = 1; r <= m; r++)
            {
                if (lower[r] == upper[r] && r < m)
                {
                    firstCut = Math.Min(firstCut, r);
                    lastCut = r;
                }
                else if (lower[r] < upper[r]) nonchain = true;
                if (upper[r] > upper[r - 1]) minBeforeA[upper[r]] = r - upper[r];
                if (lower[r] > lower[r - 1]) maxBeforeA[lower[r]] = r - lower[r];
            }
            if (!nonchain) return;
            Corridors++;
            for (int i = 0; i <= a; i++)
            {
                int offset = i * stride;
                for (int j = 0; j <= b; j++)
                {
                    int k = offset + j, r = i + j;
                    legal[k] = lower[r] <= i && i <= upper[r];
                    forward[k] = legal[k]
                        ? (k == 0 ? 1 : (i == 0 ? 0 : forward[k - stride]) + (j == 0 ? 0 : forward[k - 1]))
                        : 0;
                }
            }
            for (int i = a; i >= 0; i--)
            {
                int offset = i * stride;
                for (int j = b; j >= 0; j--)
                {
                    int k = offset + j;
                    backward[k] = legal[k]
                        ? (k == size - 1 ? 1 : (i == a ? 0 : backward[k + stride]) + (j == b ? 0 : backward[k + 1]))
                        : 0;
                }
            }
            // Weight of an insertion at a given ideal is #Q paths through that ideal.
            for (int i = 0; i <= a; i++)
            {
                int offset = i * stride;
                long row = 0;
                for (int j = 0; j <= b; j++)
                {
                    int k = offset + j;
                    row += forward[k] * backward[k];
                    prefix[k] = row + (i == 0 ? 0 : prefix[k - stride]);
                }
            }
            // In P, ranks d+1 through t have both kinds of ideals. The ranks
            // outside that interval inherit exactly Q's ideals (shifted after t).
            int dMax = Math.Min(maxEnd, firstCut - 1), uMax = Math.Min(maxEnd, m - lastCut - 1);
            bool bothMinimal = lower[1] == 0 && upper[1] == 1;
            bool bothMaximal = upper[m - 1] == a && lower[m - 1] == a - 1;
            for (int d = minEnd; d <= dMax; d++)
            {
                for (int dA = lower[d]; dA <= upper[d]; dA++)
                {
                    int dB = d - dA;
                    if (endpointMode != EndpointMode.All && d >= 2 &&
                        !RigidEndpoint(dA, dB, lower[2], upper[2], bothMinimal, endpointMode)) continue;
                    for (int u = Math.Max(minEnd, minEndSum - d); u <= uMax; u++)
                    {
                        int t = m - u;
                        for (int tA = lower[t]; tA <= upper[t]; tA++)
                        {
                            int tB = t - tA;
                            int uA = a - tA, uB = b - tB;
                            if (endpointMode != EndpointMode.All && u >= 2 &&
                                !RigidEndpoint(uA, uB, a - upper[m - 2], a - lower[m - 2], bothMaximal, endpointMode))
                                continue;
                            if (endpointMode == EndpointMode.Stable && maxAntichainEnds < 2)
                            {
                                int antichainEnds = (dA == 1 && dB == 1 ? 1 : 0) + (uA == 1 && uB == 1 ? 1 : 0);
                                if (antichainEnds > maxAntichainEnds) continue;
                            }
                            // x must be incomparable to both members of a Q antichain.
                            if (dA >= tA || dB >= tB) continue;
                            if (dA > 0 && tB < b && maxBeforeA[dA] > tB) continue;
                            if (dB > 0 && tA < a && minBeforeA[tA + 1] < dB) continue;
                            Endpoints++;
                            EvaluatePlacement(dA, dB, tA, tB);
                        }
                    }
                }
            }
        }

        private long Sum(int i, int j, int tA, int tB)
        {
            long value = prefix[tA * stride + tB];
            if (i > 0) value -= prefix[(i - 1) * stride + tB];
            if (j > 0) value -= prefix[tA * stride + j - 1];
            if (i > 0 && j > 0) value += prefix[(i - 1) * stride + j - 1];
            return value;
        }

        // For a monotone cumulative count, test its first value strictly above total/3.
        private bool XHasStrictPair(int dA, int dB, int tA, int tB, long total, long num, long den)
        {
            long bound = total * num;
            for (int lo = dA, hi = tA; lo < hi;)
            {
                int middle = (lo + hi) / 2;
                long count = Sum(dA, dB, middle, tB);
                if (den * count <= bound) lo = middle + 1;
                else
                {
                    if (den * (total - count) > bound) return true;
                    hi = middle;
                }
            }
            for (int lo = dB, hi = tB; lo < hi;)
            {
                int middle = (lo + hi) / 2;
                long count = Sum(dA, dB, tA, middle);
                if (den * count <= bound) lo = middle + 1;
                else
                {
                    if (den * (total - count) > bound) return true;
                    hi = middle;
                }
            }
            return false;
        }

        private bool WidthThree(int dA, int dB, int tA, int tB)
        {
            for (int i = dA + 1; i <= tA; i++)
                if (Math.Max(dB, minBeforeA[i]) < Math.Min(tB, maxBeforeA[i]))
                    return true;
            return false;
        }

        private void EvaluatePlacement(int dA, int dB, int tA, int tB)
        {
            long total = Sum(dA, dB, tA, tB);
            if (!exact && XHasStrictPair(dA, dB, tA, tB, total, thresholdNum, thresholdDen)) return;
            XPassed++;
            if (!WidthThree(dA, dB, tA, tB)) return;
            Eligible++;
            bool useBest = exact && thresholdDen * BestNum >= thresholdNum * BestDen;
            long cutNum = useBest ? BestNum : thresholdNum;
            long cutDen = useBest ? BestDen : thresholdDen;
            if (exact && XHasStrictPair(dA, dB, tA, tB, total, cutNum, cutDen)) return;
            long worst = 0;
            for (int i = dA; i < tA; i++)
            {
                long count = Sum(dA, dB, i, tB);
                worst = Math.Max(worst, Math.Min(count, total - count));
            }
            for (int j = dB; j < tB; j++)
            {
                long count = Sum(dA, dB, tA, j);
                worst = Math.Max(worst, Math.Min(count, total - count));
            }
            // after[k] counts Q suffixes with exactly one insertion at or after k.
            // before[k] counts Q prefixes with exactly one insertion strictly before k.
            for (int i = a; i >= 0; i--)
            {
                for (int j = b; j >= 0; j--)
                {
                    int k = i * stride + j;
                    long at = dA <= i && i <= tA && dB <= j && j <= tB ? backward[k] : 0;
                    after[k] = legal[k] ? at + (i == a ? 0 : after[k + stride]) + (j == b ? 0 : after[k + 1]) : 0;
                }
            }
            if (after[0] != total) throw new InvalidOperationException("insertion totals disagree");
            // Compute Q prefix values diagonal by diagonal. A_i precedes B_j
            // precisely when the Q prefix of size i+j-1 contains at least i A points.
            for (int r = 0; r < m; r++)
            {
                int l = lower[r], u = upper[r];
                long diagonalTotal = 0;
                for (int i = l; i <= u; i++)
                {
                    int j = r - i, k = i * stride + j;
                    long count = 0;
                    if (i > 0) count += BeforeAndAt(i - 1, j, dA, dB, tA, tB);
                    if (j > 0) count += BeforeAndAt(i, j - 1, dA, dB, tA, tB);
                    before[k] = count;
                    diagonal[i] = forward[k] * after[k] + count * backward[k];
                    diagonalTotal += diagonal[i];
                }
                if (diagonalTotal != total) throw new InvalidOperationException("diagonal totals disagree");
                long cumulative = 0;
                for (int i = l; i < u; i++)
                {
                    cumulative += diagonal[i];
                    worst = Math.Max(worst, Math.Min(cumulative, total - cumulative));
                    if (worst * cutDen > cutNum * total) return;
                }
            }
            long versusThreshold = thresholdDen * worst - thresholdNum * total;
            if (versusThreshold == 0) Equality++;
            if (versusThreshold < 0) Below++;
            long compare = worst * BestDen - BestNum * total;
            if (compare < 0)
            {
                BestNum = worst;
                BestDen = total;
                BestReps = 0;
                BestExample = null;
            }
            if (compare <= 0)
            {
                BestReps++;
                if (BestExample == null)
                {
                    BestExample = String.Format("A={0}, L=[{1}], U=[{2}], D=({3},{4}), T=({5},{6}), e={7}",
                        a, String.Join(",", lower), String.Join(",", upper), dA, dB, tA, tB, total);
                }
            }
        }

        private long BeforeAndAt(int i, int j, int dA, int dB, int tA, int tB)
        {
            int k = i * stride + j;
            if (!legal[k]) return 0;
            return before[k] + (dA <= i && i <= tA && dB <= j && j <= tB ? forward[k] : 0);
        }
    }

    private static bool RigidRank(int m, int a, int rank, int lower, int upper)
    {
        if (rank == 1 && (lower != 0 || upper != 1)) return false;
        if (rank == 2 && lower != 1 && upper != 1) return false;
        if (rank == m - 1 && (a - upper != 0 || a - lower != 1)) return false;
        if (rank == m - 2 && a - upper != 1 && a - lower != 1) return false;
        return true;
    }

    private static bool RigidEndpoint(int countA, int countB, int lower2, int upper2, bool bothMinimal, EndpointMode mode)
    {
        // The distinguished first point can initially be chosen on either chain.
        // D contains the first two points on that chain, plus at most the other first point.
        if (!bothMinimal) return false;
        if (mode == EndpointMode.Stable && countA == 1 && countB == 1)
            return lower2 == 1 || upper2 == 1;
        return (countA == 2 && countB <= 1 && lower2 == 1) ||
            (countB == 2 && countA <= 1 && upper2 == 1);
    }

    private static void Jobs(List<Job> output, int a, int b, int rank, int[] lower, int[] upper, bool rigidEnds)
    {
        if (rank == lower.Length)
        {
            output.Add(new Job { A = a, Lower = (int[])lower.Clone(), Upper = (int[])upper.Clone() });
            return;
        }
        for (int l = Math.Max(lower[rank - 1], rank - b); l <= Math.Min(lower[rank - 1] + 1, a); l++)
        {
            lower[rank] = l;
            for (int u = Math.Max(l, upper[rank - 1]); u <= Math.Min(upper[rank - 1] + 1, a); u++)
            {
                if (rigidEnds && !RigidRank(a + b, a, rank, l, u)) continue;
                upper[rank] = u;
                Jobs(output, a, b, rank + 1, lower, upper, rigidEnds);
            }
        }
    }

    private static long Gcd(long a, long b)
    {
        while (b > 0)
        {
            long r = a % b;
            a = b;
            b = r;
        }
        return a;
    }

    private static void Emit(string line, string logPath)
    {
        Console.WriteLine(line);
        if (!String.IsNullOrEmpty(logPath))
            File.AppendAllText(logPath, line + Environment.NewLine);
    }

    public static void Run(int firstOrder, int lastOrder, int minimumEndpoint, int endpointBound, int minimumEndpointSum,
        int thresholdNumerator, int thresholdDenominator, bool exact, bool rigidEnds, bool stableEnds,
        int maxAntichainEnds, int parallelism, string logPath)
    {
        // The largest arithmetic operation is a product of two extension counts.
        // Each count is at most N * binomial(N-1, floor((N-1)/2)).
        if (firstOrder < 3 || lastOrder < firstOrder || lastOrder > 28 || minimumEndpoint < 0 ||
            endpointBound < minimumEndpoint || minimumEndpointSum < 0 || thresholdNumerator < 0 || thresholdDenominator <= 0 ||
            2L * thresholdNumerator > thresholdDenominator || rigidEnds && stableEnds ||
            maxAntichainEnds < 0 || maxAntichainEnds > 2 || !stableEnds && maxAntichainEnds != 2)
            throw new ArgumentOutOfRangeException();
        EndpointMode endpointMode = rigidEnds ? EndpointMode.Rigid : stableEnds ? EndpointMode.Stable : EndpointMode.All;
        int minEnd = rigidEnds ? Math.Max(2, minimumEndpoint) : minimumEndpoint;
        int maxEnd = endpointMode == EndpointMode.All ? endpointBound : Math.Min(3, endpointBound);
        bool filterRanks = endpointMode != EndpointMode.All && minEnd >= 2;
        long gcdThreshold = Gcd(thresholdNumerator, thresholdDenominator);
        long thresholdNum = thresholdNumerator / gcdThreshold, thresholdDen = thresholdDenominator / gcdThreshold;
        string threshold = String.Format("{0}/{1}", thresholdNum, thresholdDen);
        for (int n = firstOrder; n <= lastOrder; n++)
        {
            Stopwatch clock = Stopwatch.StartNew();
            var jobs = new List<Job>();
            int depth = Math.Min(7, n);
            for (int a = 1; a <= (n - 1) / 2; a++)
                Jobs(jobs, a, n - 1 - a, 1, new int[depth], new int[depth], filterRanks);
            var searches = new Search[jobs.Count];
            Parallel.For(0, jobs.Count, new ParallelOptions { MaxDegreeOfParallelism = parallelism }, jobIndex =>
            {
                Search search = new Search(n, minEnd, maxEnd, minimumEndpointSum, exact, endpointMode,
                    maxAntichainEnds, thresholdNum, thresholdDen, jobs[jobIndex]);
                search.Rows(depth);
                searches[jobIndex] = search;
            });
            long corridors = 0, endpoints = 0, xPassed = 0, eligible = 0, equality = 0, below = 0;
            long numerator = 1, denominator = 2, reps = 0;
            string example = null;
            foreach (Search search in searches)
            {
                corridors += search.Corridors;
                endpoints += search.Endpoints;
                xPassed += search.XPassed;
                eligible += search.Eligible;
                equality += search.Equality;
                below += search.Below;
                if (search.BestReps == 0) continue;
                long compare = search.BestNum * denominator - numerator * search.BestDen;
                if (compare < 0)
                {
                    numerator = search.BestNum;
                    denominator = search.BestDen;
                    reps = 0;
                    example = search.BestExample;
                }
                if (compare <= 0)
                {
                    reps += search.BestReps;
                    if (example == null) example = search.BestExample;
                }
            }
            Emit(String.Format("N={0} corridors={1} placements={2} x-passed={3} eligible={4} at-{5}={6} below-{5}={7} seconds={8:F3}",
                n, corridors, endpoints, xPassed, eligible, threshold, equality, below, clock.Elapsed.TotalSeconds), logPath);
            if (example != null)
            {
                long gcd = Gcd(numerator, denominator);
                Emit(String.Format("  best={0}/{1}, reps={2}; {3}", numerator / gcd, denominator / gcd, reps, example), logPath);
            }
        }
    }
}
