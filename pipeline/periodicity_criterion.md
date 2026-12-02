# Adding a periodicity criterion to `DesignCriteria`

Four edits in `suasor/oracles/seesaw_leak.py`, then one test.

## 1. Helper, next to `_max_run` (around line 134)

```python
def _max_periodic(seq: str, max_period: int = 4) -> int:
    """Longest stretch of `seq` that repeats with a period of at most
    `max_period`. A perfect (CA)n repeat of length L scores L."""
    best = 0
    for p in range(1, max_period + 1):
        run = p
        for i in range(p, len(seq)):
            run = run + 1 if seq[i] == seq[i - p] else p
            best = max(best, run)
    return best
```

## 2. Field on `DesignCriteria` (after `max_common_run`)

```python
    max_periodic: int = 8              # longest stretch repeating with period <= 4
```

Add the line to the class docstring as well:

```
    max_periodic      longest stretch of a domain that repeats with period <= 4
```

8 is the published set's own worst value, reached by X5 (`CACCACCAAACTTCA`, a
period-3 stretch of 8), so the published design passes without relaxation.

## 3. Check in `domain_violations`, after the C-fraction test

```python
        per = _max_periodic(seq)
        if per > self.max_periodic:
            v.append(f"periodic stretch of {per} nt (> {self.max_periodic})")
```

## 4. Relaxation in `relaxed_to`, beside the other bounds

```python
        pers = max(_max_periodic(domains[n]) for n in names)
        ...
        if pers > c.max_periodic:
            notes.append(f"max_periodic {c.max_periodic} -> {pers}")
            c = replace(c, max_periodic=pers)
```

## 5. Test, in the leak-oracle group of `test_suasor.py`

```python
check("periodicity rejects a two-base repeat",
      not DesignCriteria().domain_ok("CAACACACACACACA"))
check("periodicity admits the published domain",
      DesignCriteria().domain_ok("CACCACCAAACTTCA"))
check("periodicity counts period 3",
      _max_periodic("CACCACCAAACTTCA") == 8)
```

## What it changes

Measured on the five winners, only the leak-route domain is affected, and only
in two seeds:

| seed | X23 found | longest periodic stretch | passes at 8 |
| --- | --- | --- | --- |
| 1 | CACTACACAACACCA | 6 | yes |
| 2 | CACAACTACAACACA | 6 | yes |
| 3 | CACTCACACACAACA | 8 | yes, at the bound |
| 4 | CAACACACACACACA | 13 | no |
| 5 | CACACTCACACTCCA | 7 | yes |

So the criterion rules out one of the five winning designs outright and puts a
second at the bound. The re-run is what says how much of the 3.5 to 3.8 from
the domains survives.
