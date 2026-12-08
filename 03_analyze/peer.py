import heapq
import numpy as np
ALPHA=.05
def critical(m,alpha):return alpha*np.arange(1,m+1)/m

def cover(start: np.ndarray, end: np.ndarray, ids: np.ndarray, demand: np.ndarray) -> list[int]:
    # At the leftmost uncovered demand, furthest-right intervals dominate shorter ones.
    ready, active, picked = [], [], []
    cursor = 0
    for spot in np.flatnonzero(demand > 0):
        while cursor < len(ids) and start[cursor] <= spot:
            heapq.heappush(ready, (-int(end[cursor]), int(ids[cursor])))
            cursor += 1
        while active and active[0] <= spot:
            heapq.heappop(active)
        while len(active) < demand[spot]:
            if not ready or -ready[0][0] <= spot:
                raise ValueError("Loss cannot be built from the declared endpoints")
            neg_end, chosen = heapq.heappop(ready)
            heapq.heappush(active, -neg_end)
            picked.append(chosen)
    return picked


class Family:
    def __init__(self, p0, p1, alpha=ALPHA):
        p0, p1 = np.asarray(p0), np.asarray(p1)
        if p0.shape != p1.shape or p0.ndim != 1 or not len(p0):
            raise ValueError("Expected equal nonempty one-dimensional families")
        if not (np.all((0 <= p0) & (p0 <= 1)) and np.all((0 <= p1) & (p1 <= 1))):
            raise ValueError("This implementation requires available p values in [0,1]")
        self.m = len(p0)
        self.cut = critical(self.m, alpha)
        self.rank = np.arange(self.m)
        self.a, self.b = (np.searchsorted(self.cut, p) for p in (p0, p1))
        self.old_counts = np.searchsorted(np.sort(p0), self.cut, side="right")
        helpful_gain = self.a > self.b
        self.gain_avail = np.cumsum(
            np.bincount(self.b[helpful_gain], minlength=self.m + 1)
            - np.bincount(self.a[helpful_gain], minlength=self.m + 1)
        )[:self.m]
        loss = np.flatnonzero(self.a < self.b)
        self.loss = loss[np.argsort(self.a[loss], kind="stable")]

    def witness(self, i: int, select: bool, *, reverse: bool = False) -> list[int]:
        inside = self.rank >= self.b[i]
        count = self.old_counts + 1 - (self.rank >= self.a[i])
        if select:
            own_gain = (self.rank >= self.b[i]) & (self.rank < self.a[i])
            need = np.maximum(0, self.rank + 1 - count)
            sites = np.flatnonzero(inside & (self.gain_avail - own_gain >= need))
            if not len(sites):
                raise ValueError("Gain cannot be built from the declared endpoints")
            q = sites[np.argmin(need[sites])]
            peers = np.flatnonzero((self.b <= q) & (self.a > q))
            peers = peers[peers != i][:need[q]]
            assert len(peers) == need[q]
            return peers.tolist()
        need = np.where(inside, np.maximum(0, count - self.rank), 0)
        if not np.any(need):
            return []
        ids = self.loss[self.loss != i]
        if reverse:
            s, e = self.m - self.b[ids], self.m - self.a[ids]
            order = np.argsort(s, kind="stable")
            return cover(s[order], e[order], ids[order], need[::-1])
        return cover(self.a[ids], self.b[ids], ids, need)
