import os
import sys
from sys import setrecursionlimit

setrecursionlimit(10000)


def reduce_masks(masks):
    """Drop empty/duplicate masks and any mask contained in another."""
    uniq = list({m for m in masks if m})
    uniq.sort(key=int.bit_count, reverse=True)
    kept = []
    for m in uniq:
        for big in kept:
            if m & ~big == 0:
                break
        else:
            kept.append(m)
    return kept


class Solver:
    """Exact minimum set cover for one connected component.

    Elements are relabelled by increasing frequency (ties: smaller
    conflict neighbourhood first), so the lowest set bit of an uncovered
    mask is always a rarest uncovered element.  Search is iterative
    deepening on the answer k, branching over the sets covering that
    element.  Two bounds prune the tree: a greedy packing (elements no
    two of which share a set each need their own set) and the sum of the
    k largest set gains, maintained for all sets at once as packed
    8-bit fields of one big integer (SWAR), updated incrementally as
    elements get covered.  A memo records residuals already proven
    uncoverable with a given budget.
    """

    def __init__(self, masks, full):
        # Frequency and conflict size of each element, by iterating bits.
        freq = {}
        conflict0 = {}
        for m in masks:
            r = m
            while r:
                lsb = r & -r
                freq[lsb] = freq.get(lsb, 0) + 1
                conflict0[lsb] = conflict0.get(lsb, 0) | m
                r ^= lsb
        elems = sorted(freq, key=lambda b: (freq[b],
                                            conflict0[b].bit_count()))
        relabel = {bit: 1 << i for i, bit in enumerate(elems)}
        self.pop = len(elems)
        self.full = (1 << self.pop) - 1
        new_masks = []
        covering = [[] for _ in range(self.pop)]
        conflict = [0] * self.pop
        vec = [0] * self.pop
        for i, m in enumerate(masks):
            nm = 0
            r = m
            while r:
                lsb = r & -r
                nm |= relabel[lsb]
                r ^= lsb
            new_masks.append(nm)
            field = 1 << (8 * i)
            r = nm
            while r:
                lsb = r & -r
                e = lsb.bit_length() - 1
                covering[e].append(nm)
                conflict[e] |= nm
                vec[e] |= field
                r ^= lsb
        self.masks = tuple(new_masks)
        self.covering = covering
        self.conflict = conflict
        self.vec = vec
        self.max_size = max(m.bit_count() for m in self.masks)
        ones = 0
        for i in range(len(self.masks)):
            ones |= 1 << (8 * i)
        self.hi = ones << 7
        self.t_ones = [t * ones for t in range(64)]
        root_x = 0
        for v in vec:
            root_x += v
        self.root_x = root_x
        self.nodes = 0

    def packing(self, unc):
        cnt = 0
        conflict = self.conflict
        while unc:
            e = (unc & -unc).bit_length() - 1
            cnt += 1
            unc &= ~conflict[e]
        return cnt

    def greedy(self):
        unc = self.full
        cnt = 0
        masks = self.masks
        while unc:
            best_gain = 0
            best_mask = 0
            for m in masks:
                g = (m & unc).bit_count()
                if g > best_gain:
                    best_gain = g
                    best_mask = m
            if best_gain == 0:
                return 10 ** 9
            unc &= ~best_mask
            cnt += 1
        return cnt

    def primal_dual(self):
        """Greedy primal-dual cover; returns (cover size, dual bound).

        Element weights rise uniformly on uncovered elements until some
        set is tight (weights inside it sum to 1); that set joins the
        cover.  The final weights are dual feasible, so their sum bounds
        any cover from below.
        """
        masks = self.masks
        residual = [1.0] * len(masks)
        unc = self.full
        cnt = 0
        dual = 0.0
        while unc:
            best_i = -1
            best_ratio = None
            for i, m in enumerate(masks):
                g = (m & unc).bit_count()
                if g:
                    ratio = residual[i] / g
                    if best_ratio is None or ratio < best_ratio:
                        best_ratio = ratio
                        best_i = i
            if best_i < 0:
                return 10 ** 9, dual
            dual += best_ratio * unc.bit_count()
            for i, m in enumerate(masks):
                g = (m & unc).bit_count()
                if g:
                    residual[i] -= best_ratio * g
            unc &= ~masks[best_i]
            cnt += 1
        return cnt, dual

    def solve(self):
        lb = self.packing(self.full)
        ub = self.greedy()
        if lb >= ub:
            return ub
        pd_ub, dual = self.primal_dual()
        if pd_ub < ub:
            ub = pd_ub
        dual_lb = int(dual + 1e-9)
        if dual > dual_lb + 1e-9:
            dual_lb += 1
        if dual_lb > lb:
            lb = dual_lb
        need = -(-self.pop // self.max_size)
        if need > lb:
            lb = need
        if lb >= ub:
            return ub

        covering = self.covering
        conflict = self.conflict
        vec = self.vec
        hi = self.hi
        t_ones = self.t_ones
        max_size = self.max_size
        failed = {}
        nodes = [0]

        def can(unc, k, x):
            """True iff unc can be covered by at most k sets.

            x packs every set's current gain in 8-bit fields.
            """
            if not unc:
                return True
            if k <= 0:
                return False
            if failed.get(unc, -1) >= k:
                return False
            nodes[0] += 1
            pop = unc.bit_count()
            if pop > k * max_size:
                failed[unc] = k
                return False
            # Packing bound, stopping as soon as it exceeds k.
            rest = unc
            cnt = 0
            while rest:
                e = (rest & -rest).bit_length() - 1
                cnt += 1
                if cnt > k:
                    failed[unc] = k
                    return False
                rest &= ~conflict[e]
            # Sum of the k largest gains must reach pop.  The number of
            # fields with gain >= t is one SWAR comparison; summing
            # min(k, that count) over t gives the top-k sum.
            xh = x | hi
            total = 0
            t = 1
            while t <= max_size:
                c = ((xh - t_ones[t]) & hi).bit_count()
                if not c:
                    break
                total += k if c > k else c
                if total >= pop:
                    break
                t += 1
            if total < pop:
                failed[unc] = k
                return False
            if k == 1:
                # Some set has gain == pop iff it covers unc.
                if (xh - t_ones[pop]) & hi:
                    return True
                failed[unc] = 1
                return False
            e = (unc & -unc).bit_length() - 1
            cands = []
            for m in covering[e]:
                gain = m & unc
                cands.append((-gain.bit_count(), gain, m))
            cands.sort()
            # Keep only maximal gains: a candidate whose gain is
            # contained in another's leads nowhere the larger cannot.
            maximal = []
            for _, gain, m in cands:
                for kept_gain, _ in maximal:
                    if gain & ~kept_gain == 0:
                        break
                else:
                    maximal.append((gain, m))
            for gain, m in maximal:
                cx = x
                g = gain
                while g:
                    lsb = g & -g
                    cx -= vec[lsb.bit_length() - 1]
                    g ^= lsb
                if can(unc & ~m, k - 1, cx):
                    return True
            if failed.get(unc, -1) < k:
                failed[unc] = k
            return False

        for k in range(lb, ub):
            if can(self.full, k, self.root_x):
                self.nodes = nodes[0]
                return k
        self.nodes = nodes[0]
        return ub


def solve_case(u, masks):
    full = (1 << u) - 1
    masks = reduce_masks(masks)
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    if full in masks:
        return 1
    # Split into connected components; answers add up.
    total = 0
    remaining = full
    while remaining:
        comp = remaining & -remaining
        while True:
            grown = comp
            for m in masks:
                if m & comp:
                    grown |= m
            grown &= remaining
            if grown == comp:
                break
            comp = grown
        remaining &= ~comp
        sub = reduce_masks([m & comp for m in masks if m & comp])
        if comp in sub:
            total += 1
        else:
            total += Solver(sub, comp).solve()
    return total


def solve_data(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    t = nums[0]
    out = []
    for _ in range(t):
        if pos + 1 >= len(nums):
            break
        u = nums[pos]
        m = nums[pos + 1]
        pos += 2
        masks = []
        for _ in range(m):
            if pos >= len(nums):
                break
            k = nums[pos]
            pos += 1
            mask = 0
            for x in nums[pos:pos + k]:
                mask |= 1 << x
            pos += k
            masks.append(mask)
        out.append(str(solve_case(u, masks)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    try:
        names = [n for n in os.listdir("/input") if n.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve_data(data)
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + name[:-3] + ".out", "w") as fh:
            fh.write(result)
    else:
        sys.stdout.write(solve_data(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
