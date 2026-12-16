# Repository hooks

Enable the tracked hooks after cloning:

```bash
git config core.hooksPath .githooks
```

The pre-commit hook rejects staged `.parquet` and `.pkl` files larger than
1 MiB. Smaller files remain trackable. The check uses the staged blob rather
than the working-tree file, so it validates exactly what would be committed.
