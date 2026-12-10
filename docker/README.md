# Docker

`../Dockerfile` builds the tables-only tier: Python 3.9, numpy<2 and scikit-learn 1.0.2, which is
everything `tools/verify_release.py` and the table-level verification scripts need.

**It has not been tested.** It is included because a reviewer asked for a container recipe, and it
is more useful as a precise statement of the dependency set than as a turnkey image. Treat a
successful `docker build` as the first thing to check, not as given.

PyRosetta is deliberately absent. It is licensed per user and not redistributable, so a container
that bundled it could not be published. To re-run stages S1, S2 and S5 in a container, add your own
wheel at build time:

```dockerfile
COPY pyrosetta-<version>-cp39-cp39-linux_x86_64.whl /tmp/
RUN pip install /tmp/pyrosetta-<version>-cp39-cp39-linux_x86_64.whl
```

and remember that PyRosetta will not open a path containing a space.
