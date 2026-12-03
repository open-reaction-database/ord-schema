---
name: publish-artifacts
description: Use when publishing derived artifacts (projections, structures, arrivals, pivots, occurrences) to the ord-artifacts Hugging Face repository, adding a new ord-data dataset to the published artifacts, re-deriving after an RDKit upgrade or an ARTIFACT_SCHEMA_VERSION bump, running ord_schema.scripts.upload_artifacts, or updating the ord-artifacts dataset card.
---

# Publishing derived artifacts

`upload_artifacts` publishes whatever complete build it is given at the repository root,
replacing the build there; earlier builds stay in its history. It refuses a tree that is
not one consistent build, and refuses to delete published files without
`--allow_deletes`, so a tree missing datasets the repository holds is refused. A tree
holding only some datasets is still a consistent build, though, and the deletes cannot
see a dataset the repository does not hold yet, nor anything on the first publish:
`fetch_artifacts` would serve that partial build to every reader.
`scripts/check_tree.py` closes that gap: **run it before every upload.**

## In GitHub Actions

The **Derive artifacts** workflow
([`derive_artifacts.yml`](../../../.github/workflows/derive_artifacts.yml)) runs the
steps below on a fresh runner when dispatched from the Actions tab. It derives into an
empty tree, so no file is skipped as current, and writes the comparison with the
published build and the dry run to the run's summary. Its `publish` job then waits on
the `ord-artifacts` environment: read the summary, confirm any change of schema version
or RDKit, and approve. The environment requires a reviewer and accepts runs from `main`
only. The job holds no Hugging Face token: ord-artifacts lists this workflow under
Settings → Trusted Publishers (repository `open-reaction-database/ord-schema`, branch
`main`, workflow `derive_artifacts.yml`), and each upload step exchanges the job's
GitHub OIDC token for an hour-long token that writes to ord-artifacts alone. On the
standard 4-vCPU runner, the first run's derive took 1 h 51 min (2026-12-03, 94
datasets): projections 29 min, structures and arrivals 39 min, pivots 42 min,
occurrences 12 s.

The index of first commits lives in ord-artifacts at `indexes/arrivals_index.parquet`,
outside the directories `upload_artifacts` manages. Each run extends the published
index and publishes it after the build. `rebuild_index` walks from the root instead
(step 2); a run needs it, or an index pushed by hand, when ord-artifacts holds none.
Either way the dataset versions come from the Hugging Face mirror, and from GitHub's
LFS store for any the mirror lacks. `allow_deletes` passes
`--allow_deletes` to the dry run and the upload; see
[When the upload refuses to delete](#when-the-upload-refuses-to-delete) for when it is
meant.

## Setup

Run everything with the repository's `.venv`, synced with the `search` and `huggingface`
extras. Its RDKit is the one the tree is stamped with; under another (the conda `ord`
env, for one) every file reads stale and a derive rebuilds the whole corpus.

```sh
ORD_DATA=~/ord/ord-data
ARTIFACTS=~/ord/artifacts
ARRIVALS_INDEX=~/ord/arrivals_index.parquet
PREVIOUS=~/ord/artifacts-previous
```

## Steps

1. **Update the source.** `git -C $ORD_DATA pull`, then `git -C $ORD_DATA lfs pull`:
   `data/` is in LFS, and a pointer file is not a dataset.

2. **Walk ord-data's history** into the index of each reaction's first commit. It
   extends the index at `$ARRIVALS_INDEX` from its head, so after the first walk it
   reads only the commits since. With no local index, start from the published one:

   ```sh
   cp "$(hf download open-reaction-database/ord-artifacts \
       indexes/arrivals_index.parquet --repo-type=dataset)" $ARRIVALS_INDEX
   ```

   Then walk:

   ```sh
   git -C $ORD_DATA lfs fetch origin $(git -C $ORD_DATA rev-list --first-parent main)
   python -m ord_schema.artifacts.scripts.index_arrivals \
       --ord_data=$ORD_DATA --output=$ARRIVALS_INDEX
   ```

   The walk reads every version of every dataset file on the chain it walks. The
   Hugging Face mirror holds them all, those replaced before it began on its
   `github-history` branch. Where that fetch reports objects the mirror does not have,
   fetch them from GitHub's LFS store, which costs GitHub bandwidth:

   ```sh
   git -C $ORD_DATA -c lfs.url=https://github.com/open-reaction-database/ord-data.git/info/lfs \
       lfs fetch origin $(git -C $ORD_DATA rev-list --first-parent main)
   ```

3. **Derive into the full tree.** First copy the tree as it stands, to compare against
   in step 4; on APFS, `cp -c` clones it without using space. Remove the last run's
   `$PREVIOUS` first, or `cp` nests the copy inside it.

   ```sh
   cp -Rc $ARTIFACTS $PREVIOUS
   python .claude/skills/publish-artifacts/scripts/derive_tree.py \
       --ord_data=$ORD_DATA --root=$ARTIFACTS --index=$ARRIVALS_INDEX --jobs=8
   ```

   It runs projections, then structures and arrivals, as `--jobs` single-threaded
   processes, one file each, then pivots and occurrences as one all-core DuckDB process
   each, so one level of parallelism runs at a time. Each derive skips files whose
   stamps are current, so a new dataset costs only its own files; an RDKit upgrade or a
   schema bump makes every file stale. A stamp names the inputs, not the deriving code,
   so after a code change that alters what an artifact holds, pass `--force`.

4. **Compare with the previous build.** Counts the rows that changed in each column,
   so a change nobody meant to make shows up before it is published:

   ```sh
   python .claude/skills/publish-artifacts/scripts/compare_builds.py \
       --old=$PREVIOUS --new=$ARTIFACTS
   ```

   Report what changed, and why, when asking to upload.

5. **Check the tree against ord-data.** Needs the network for the mirror listing:

   ```sh
   python .claude/skills/publish-artifacts/scripts/check_tree.py \
       --root=$ARTIFACTS --ord_data=$ORD_DATA --index=$ARRIVALS_INDEX
   ```

   It requires every Parquet dataset in the checkout to have exactly one projection
   stamped with its current content hash, the checkout to hold the same datasets as the
   ord-data mirror on `main`, byte for byte, the index to be walked to the checkout's
   `HEAD`, and every arrivals artifact to come from that index's history. A
   mismatch is fixed by walking, deriving, or updating the checkout, never by uploading
   anyway.

6. **Dry run.**

   ```sh
   python -m ord_schema.scripts.upload_artifacts --root=$ARTIFACTS --dry_run \
       --message="Derive from ord-data $(git -C $ORD_DATA rev-parse --short HEAD)"
   ```

   Read the artifact schema version and RDKit it reports against the build it replaces.
   The same pair updates that build; a new one switches every reader at once, and
   readers left on the old pair have to pass an earlier revision, so confirm the switch
   with the user. The count of files to upload is the whole tree; unchanged files drop
   out only inside the real commit.

7. **Upload,** with the same command minus `--dry_run`, once the user has confirmed: it
   publishes. It needs `hf auth login` or `$HF_TOKEN` with write access, and logs the
   commit URL. Then push the index the build was derived with, so the workflow's next
   run extends the same walk; an unchanged index makes no commit:

   ```sh
   hf upload open-reaction-database/ord-artifacts \
       $ARRIVALS_INDEX indexes/arrivals_index.parquet --repo-type=dataset \
       --commit-message="Walk ord-data to $(git -C $ORD_DATA rev-parse --short HEAD)"
   ```

8. **Push the dataset card and license** on the first publish, and whenever
   [`dataset_card.md`](dataset_card.md) or ord-data's `LICENSE` changes. The card is the
   repository's `README.md` and ord-data's `LICENSE` its `LICENSE`; `upload_artifacts`
   touches neither. Change the card here, through a PR, so the Hub's README is always a
   copy of this file. A schema bump that changes the columns the `projections` config
   names needs its `dataset_info` changed too, and a change to ord-data's license needs
   the card's `license` and License section changed with it. Push both once the user
   has confirmed: pushing publishes too, and an unchanged file makes no commit.

   ```sh
   hf upload open-reaction-database/ord-artifacts \
       .claude/skills/publish-artifacts/dataset_card.md README.md --repo-type=dataset \
       --commit-message="Update the dataset card"
   hf upload open-reaction-database/ord-artifacts \
       $ORD_DATA/LICENSE LICENSE --repo-type=dataset \
       --commit-message="Copy the ord-data license"
   ```

   Then check that the [dataset viewer](https://huggingface.co/datasets/open-reaction-database/ord-artifacts/viewer)
   shows rows for both configs. From the shell, each config should print a row count
   rather than an error:

   ```sh
   for config in projections structures; do
       curl -s "https://datasets-server.huggingface.co/first-rows?dataset=open-reaction-database/ord-artifacts&config=$config&split=train" \
           | jq '.error // (.rows | length)'
   done
   ```

   The viewer reprocesses the repository after each commit, so give it a few minutes
   before reading an error as final. `datasets` has no type for the projection's MAP
   columns, so the `projections` config selects three columns and `dataset_info`
   declares their features. Keep both when editing the card: `columns` alone fails,
   because features are inferred from the full schema first. If `projections` still
   errors, cut the card to the `structures` config alone: drop the `projections` config
   and its `dataset_info`, make `structures` the default, rewrite the viewer sentence,
   land that here, and push again.

## When the upload refuses to delete

The refusal names a count per artifact directory. Rerun the dry run with `--allow_deletes` to list
the files, and pass `--allow_deletes` only when each one is meant to go: a dataset
removed from ord-data, or a pivot level or indexed path the library no longer derives.
Files of datasets that ord-data still holds mean the tree is short, which step 5 should
already have caught.

## Common mistakes

| Mistake | What happens |
| --- | --- |
| Deriving a new dataset into an empty directory and uploading that | A one-dataset build: refused once the repository holds other datasets; on the first publish it goes up, and every reader fetches one dataset. Step 5 catches both. |
| Skipping `derive_arrivals` | The tree restates fewer datasets in `arrivals/` than in `projections/`; `upload_artifacts` refuses it. |
| Deriving before walking the commits just pulled | A projection holding a reaction the index lacks refuses to derive its arrivals artifact; walk first. |
| Running the derive scripts side by side by hand | DuckDB takes every core in each pivots or occurrences process, so two of them, or one beside per-file runs, oversubscribe the machine. `derive_tree.py` runs one level of parallelism at a time. |
| Deriving under the conda `ord` env | Every file reads stale; the corpus re-derives under the older RDKit, and uploading it replaces the published build with one that readers on the newer RDKit refuse. |
| Passing `--allow_deletes` to get past a refusal | Deletes published datasets from the build readers fetch. |
| Reading the dry run's upload count as the size of the change | It is every file in the tree; a new dataset still reads as all of them. |
| Editing the README on the Hub | The next push of `dataset_card.md` overwrites the edit. |
