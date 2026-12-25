# Scripts

The catalogue of every check, grouped by block, is in the [top-level README](../README.md). It is generated from `run_all.py`, which is what runs them, so it cannot drift from what is actually executed.

```
python run_all.py            # every check
python run_all.py C D        # only the blocks named
```

Exit code 0 if everything passes. Each of the 95 check scripts states its claims as `assert` statements and fails if a result moves. Tested with Python 3.12.3 and the versions pinned in `../requirements.txt`.
