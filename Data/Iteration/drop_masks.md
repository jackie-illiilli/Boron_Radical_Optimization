# Historical exclusion masks for the ortho and para searches

**The ortho-stage filter removed 12,849 additional feasible conditions.**
The corresponding count on the original grid is 12,932. The difference is
83 combinations containing unavailable borane 3.

## What the two files contain

- [drop_n.pkl](drop_n.pkl) records the conditions excluded after the meta
  search, before the ortho search. It stores integer flags (0 or 1).
- [drop_p.pkl](drop_p.pkl) records **all** conditions excluded before the
  para search. It stores Boolean flags and includes every exclusion in
  `drop_n`. Adding the two mask totals would count the first exclusions twice.

Each entry refers to one candidate combination. A value of 1 or `True`
means excluded. The original BO implementation
combines the classifier output with the previous mask using
`result_ = (result == 1) | (droped_n == 1)`. The additional exclusions are
therefore `p & ~n`, where both arrays have been converted to Boolean.

## Reconciling the counts

| Step | Original grid | Feasible grid (boranes 3 and 17 removed) |
| --- | ---: | ---: |
| Initial combinations | 222,768 | 205,632 |
| Excluded after meta (`n`) | 2,751 | 2,751 |
| Remaining for ortho | 220,017 | 202,881 |
| Newly excluded after ortho (`p & ~n`) | 12,932 | 12,849 |
| Cumulative exclusions before para (`p`) | 15,683 | 15,600 |
| Remaining for para | 207,085 | **190,032** |

Each unavailable borane accounts for 14 thiols × 9 initiators × 17 solvent
systems × 4 loadings = 8,568 combinations. Removing both eliminates 17,136
combinations before activity filtering. The earlier figure of **19,887**
combined these 17,136 with the 2,751 meta exclusions. Only the latter were
flagged by `drop_n`.

On the original grid, 15,683 − 2,751 = 12,932 additional exclusions.
Of these, 83 involve borane 3 and none involve borane 17. Those 83 have
already been removed from the feasible grid. Subtracting them again from
the remaining pool would give 189,949 instead of 190,032.

For the manuscript and SI, use **205,632 → 202,881 → 190,032**. These are
candidate counts after availability and activity filtering, before any
further removal of previously tested combinations for validation.

## Reproduce the counts

Both arrays use the original 222,768-row order from commit `bf6638a`.
The notebook used NumPy's default `meshgrid` indexing followed by
`.T.reshape(-1, 5)`. The thiol index varies fastest, followed by borane,
initiator, solvent and loading. Keep the original 26 boranes in this order
until the masks are aligned. The current reagent table has only 24 boranes.

Run the following from the repository root with NumPy. Load only trusted
pickle files. This check uses the saved masks and requires no model fitting.

```python
from pathlib import Path
import pickle
import numpy as np

folder = Path("Data/Iteration")

def read_mask(name):
    with (folder / name).open("rb") as f:
        raw = np.asarray(pickle.load(f))
    assert raw.shape == (222768,) and np.isin(raw, [0, 1]).all()
    return raw.astype(bool)

n = read_mask("drop_n.pkl")
p = read_mask("drop_p.pkl")
assert not (n & ~p).any()

# Original reagent IDs, in the order used to enumerate the grid.
solvents = [3000, 3001, 3002, 3003, 3004, 3006, 3007, 3010, 3011,
            3012, 3013, 3014, 3016, 3017, 3018, 3019, 3020]
axes = (range(26), range(2000, 2014), range(4000, 4009),
        solvents, [1.5, 2.0, 2.5, 3.0])
grid = np.array(np.meshgrid(*axes)).T.reshape(-1, 5)
borane = grid[:, 0]
feasible = ~np.isin(borane, [3, 17])
additional = p & ~n

def counts(pool):
    # Same row order as the table above.
    return tuple(int((pool & mask).sum()) for mask in
                 (pool, n, ~n, additional, p, ~p))

original = counts(np.ones_like(n))
available = counts(feasible)
assert original == (222768, 2751, 220017, 12932, 15683, 207085)
assert available == (205632, 2751, 202881, 12849, 15600, 190032)
assert [(additional & (borane == b)).sum() for b in (3, 17)] == [83, 0]
print("Original grid", original)
print("Feasible grid", available)
```
