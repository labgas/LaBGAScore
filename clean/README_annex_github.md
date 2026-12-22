# clean — GitHub authentication and reclaiming space with git-annex

Server operations rather than analysis code: how the GitHub PAT that all clones under
`/data/master_github_repos` share is stored and rotated (with
`labgascore_rotate_github_pat.sh`, the one script here), and the nine ways
`git annex drop` goes wrong when reclaiming space in a study's datasets. Split out of
[`README.md`](README.md) on 2026-12-22. The measured incidents behind each rule are in
[`VALIDATION.md`](VALIDATION.md#readme_annex_githubmd-github-and-git-annex).

## Contents

- [GitHub authentication, and rotating the PAT](#github-authentication-and-rotating-the-pat)
- [Reclaiming space with `git annex drop` — nine ways it goes wrong](#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong)

## GitHub authentication, and rotating the PAT

| file | |
|---|---|
| `labgascore_rotate_github_pat.sh` | updates every place the GitHub PAT is stored, from one file, **after validating it against the API** so a bad paste cannot replace working credentials with broken ones |

All clones under `/data/master_github_repos` use HTTPS remotes and share one
PAT, stored in **three** places that must agree — `~/tokens/<file>` (the copy
you keep), `~/.git-credentials` (`credential.helper=store`, used by git), and
`~/.config/gh/hosts.yml` (used by `gh`). The script writes the last two from the
first and verifies with an authenticated `ls-remote`.

**Two things make an expired token hard to recognise.** First, the error names
the wrong thing:

```
remote: Invalid username or token. Password authentication is not supported
fatal: Authentication failed for 'https://github.com/labgas/<repo>.git/'
```

That appears only *after* git has given up on the stored credential and
prompted, because `credential.helper=store` **erases** a credential the server
rejects — so `~/.git-credentials` is left **empty (0 bytes)** and what actually
failed is the password typed at the prompt, which can never work (GitHub
removed password auth for git operations in 2021). `gh auth status` names the
real cause directly: *"The token in ~/.config/gh/hosts.yml is invalid."*

Second, **an expired token breaks reads too**, not just pushes. `~/.gitconfig`
carries

```
git config --global 'http.https://github.com/.proactiveAuth' basic
```

which exists because git sends no credentials when fetching a *public* repo —
GitHub answers the anonymous request with 200, so git never sees the 401 that
would make it consult the credential helper, and every fetch went against the
server's IP-wide anonymous quota, which GitHub began throttling on 2026-09-03.
(Neither `gh auth login` nor `gh auth setup-git` fixes that: they register a
helper, and a helper that is never consulted changes nothing. Requires git
≥ 2.46.) The side effect is that with no valid credential git now *demands* one
for public repos instead of falling back to anonymous, so headless fetches hang
or fail rather than quietly working.

**Scopes:** pushing needs only `repo`. `gh` additionally requires `read:org`
and refuses a classic token without it — which is why the script's `gh` step is
non-fatal and exits 3 rather than 1: a token that is fine for git should not be
reported as a total failure. Nothing here needs `admin:org` or `delete_repo`.

## Reclaiming space with `git annex drop` — nine ways it goes wrong

None of this is in the DataLad docs in one place, and every one has cost real
time on this server. Measured examples for #1–#5 are from `proj_bitter-reward`,
2026-10-02, and are given below; those for #3 (recurrence) and #6–#9 are in
[`VALIDATION.md`](VALIDATION.md#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong).

**1. `dropunused` works from a single shared list, not one list per remote.**
`git annex unused` writes `.git/annex/unused`, and **every invocation overwrites
it**. `git annex dropunused --from <remote> all` then operates on whatever that
file currently holds, regardless of the `--from` you pass to the *drop*. So this
sequence silently reclaims nothing:

```bash
git annex unused --from gin          # 319 keys, 163.89 GB  -> written to the list
git annex unused                     # 4 local keys         -> OVERWRITES the list
git annex dropunused --force --from gin all   # drops those 4, not the 319
```

It exits 0 and reports success. Always regenerate the list for the remote
*immediately* before the drop, in one chain, with nothing in between:

```bash
git annex unused --from gin && git annex dropunused --force --from gin all
```

**2. Push the deletion before dropping.** Until the commit that removed the files
is on the remote, that remote's `master` still references their content, so the
content is not "unused" there and the drop reclaims nothing — again silently.

**3. Diff the key sets before any forced drop, because annex deduplicates by
content hash.** One object can back identical files in several models. In
`proj_bitter-reward/firstlevel`, all **84** `mask.nii` files across four models
shared a single key — SPM's analysis mask does not depend on the motion
regressors, so the defective and corrected fits produced byte-identical masks. A
path-scoped `git annex drop --force model_1_food_images model_2_FID` would have
destroyed the mask for the two models being *kept*.

**Prefer `dropunused` precisely because its key list is computed from
reachability rather than from paths** — a key still referenced by anything cannot
appear in it. Verify anyway, since it is two commands:

```bash
git annex unused --from gin | grep -oE '(MD5E|SHA256E)-[^ ]+' | sort -u > /tmp/unused.txt
git annex find --include '*' --format='${key}\n' | sort -u > /tmp/used.txt
comm -12 /tmp/unused.txt /tmp/used.txt     # MUST be empty
```

**4. `numcopies` will refuse, and `--force` means the content is gone.** Where
the remote holds the only copy — normal here, since local content is routinely
dropped — the drop fails with *"Could not verify the existence of the 1 necessary
copy"* on every key. Overriding with `--force` destroys the last copy: git keeps
the filenames in history, so checking out the pre-removal commit afterwards gives
broken annex symlinks with nothing behind them. For a superseded model that is
the intent; know that refitting is the only way back.

Related: **drop from the remote first, while you still hold a local copy.** Then
`numcopies` is satisfied by the local copy and that step needs no `--force` at
all — only the final copy does. Doing it the other way round forces both steps
and gives up the check earlier than necessary.

**5. After dropping, push again — the location log changed even though nothing
else did.** A drop does not touch the working tree or `master`; `git status` stays
clean and `master` stays at the same commit, so it looks like there is nothing to
save or push. But the drop records "this remote no longer has these keys" in the
location log, which lives on the **`git-annex` branch**. Measured after the two
drops above: `master` 0 ahead, `git-annex` **3 ahead** in `derivatives` and **2
ahead** in `firstlevel`.

Until that is pushed, the remote's own copy of the log still claims it holds
content it has deleted, so a later `datalad get` from a fresh clone is told the
content is available, tries to fetch it, and fails confusingly instead of
reporting cleanly that it is gone. `datalad save` is **not** what you want here —
nothing in the tree changed — just:

```bash
datalad push --to gin      # transfers no content, only the log commits
```

A worked sequence that gets the first five right:

```bash
cd <subdataset>
git rm -r <superseded_model> && datalad save -m "remove ..."   # 1. remove
datalad push --to gin                                          # 2. push FIRST
git annex unused --from gin                                    # 3. list, then verify
#    ... run the comm check above ...
git annex dropunused --force --from gin all                    # 4. drop, nothing in between
datalad push --to gin                                          # 5. push the location log
```

Verify afterwards that nothing still needed was taken — this should print 0:

```bash
git annex find --not --in gin | wc -l
```

The five above all concern **unused** keys — content no longer referenced by the
tree. Three of the next four only bite once you start dropping content that is
**still tracked**.

**6. Dropping tracked content is a different operation, and there `datalad push`
DOES undo it.** Step 5 above is safe for unused keys precisely because nothing in
the tree references them, so the push moves no content. But a *selective* drop —
keeping a model's files in the tree while removing their content from the remote
— is the opposite case: `datalad push` exists to make the sibling hold everything
the tree references, so it re-uploads exactly what you just dropped. Example: a
push meant only to sync the location log after a selective drop in
`proj_cfs/secondlevel` began re-uploading the dropped models
([measured](VALIDATION.md#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong)).
After a selective drop of **tracked** content, publish refs only:

```bash
git push git@gin.g-node.org:/labgas/<repo>.git master:master git-annex:git-annex
```

That carries the location log and no content. Verify against the remote itself
rather than the log: `git annex checkpresentkey <key> gin` queries it directly and
signals through its **exit status** (0 present, 1 absent) while printing nothing,
so capture `$?`.

**7. `git annex unused` counts the branch's whole history, so it understates
badly.** A version superseded in place is still reachable from the commit that
held it, and `unused` therefore calls it used. To count only the branch tip:

```bash
git annex unused --used-refspec='+refs/heads/master'
```

Example: on `proj_discoverie/derivatives` the tips-only form found far more than
the default, almost all unzipped images superseded in place by their `.nii.gz`
twins ([measured](VALIDATION.md#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong)).
The refspec needs a `+`/`-` prefix — `--used-refspec='HEAD'` errors with *"bad
refspec item"*, which reads like nothing to do.

Dropping that extra set means old commits can no longer be checked out **with
content**; the current tree is untouched. Decide that deliberately.

**Every `unused` run rewrites `.git/annex/unused`, which is the numbering
`dropunused` consumes.** Run the default scan between a tips-only scan and the
drop and `dropunused 1-<N>` silently addresses a different, smaller set. Re-run
the exact scan you intend to drop from, immediately before dropping, and do not
interleave another.

**8. A local unused list cannot see keys that were never local.** `git annex
unused` examines the local object store, so content that only ever existed on the
remote is invisible to it. Scan the remote instead:

```bash
git annex unused --from gin
```

Example: in `proj_discoverie` this found a whole first-level model long since
removed from the tree, which no local list showed
([measured](VALIDATION.md#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong)).
Such keys are single-copy by definition, so dropping them needs `--force` and is
permanent — diff against the current tree first:

```bash
git annex unused --from gin | awk '/^ +[0-9]+ +[A-Z]/{print $2}' | sort -u > /tmp/u.txt
git annex find --format='${key}\n' | sort -u > /tmp/cur.txt
comm -12 /tmp/cur.txt /tmp/u.txt | wc -l        # must be 0
```

**9. The `gin` remote's fetch URL is often https while its push URL is ssh.**
Push works; anything that **reads** from GIN blocks forever on a username prompt
that never arrives, with no error. Example: a `git annex drop` in
`proj_discoverie/firstlevel` stalled at zero I/O
([measured](VALIDATION.md#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong)).
Two consequences: address GIN by its ssh URL explicitly, and treat every
`gin/master` remote-tracking ref as stale — `git rev-list --count gin/master..HEAD`
is then meaningless. Get the real tip with:

```bash
git ls-remote "$(git remote get-url --push gin)" refs/heads/master
```

### Telling a re-gzip from a real result

Two places in this workflow produce a file that differs from its recorded key
while containing the same data, and both look like new output:

- **A typechange whose size matches the committed key exactly but whose md5
  differs** is a recompression. Only the gzip header's embedded mtime changed. 38
  such `s6-*rest*.nii.gz` files (53.65 GB) turned up in
  `proj_discoverie/derivatives`; saving them would have added 53.65 GB of
  duplicate content locally and the same again to the push backlog. `git checkout`
  restored the symlinks instead. Confirm by comparing **decompressed** md5s before
  deciding.
- **A `.nii` orphan alongside a tracked `.nii.gz`**: because annex keys are
  `MD5E-s<size>--<md5>` — size plus MD5 of the content — you can derive the key
  the unzipped twin *would* have and look it up directly:

```bash
sz=$(gunzip -c file.nii.gz | wc -c); md5=$(gunzip -c file.nii.gz | md5sum | cut -d' ' -f1)
grep -F "MD5E-s${sz}--${md5}.nii" /tmp/unused_list.txt
```

A hit proves `gunzip` reproduces the orphan bit-for-bit. This replaces
`git annex whereused`, which is far too slow at this scale
([measured](VALIDATION.md#reclaiming-space-with-git-annex-drop--nine-ways-it-goes-wrong)).

### One more on #3, because it recurred

The key-set diff in #3 is needed on **every** drop, including ones that look safe
because the dropped paths all have local copies — local copies protect the
*dropped* model, not the *kept* ones. Example: per-ROI mask files (`Amyg_L.nii`,
`aINS_R.nii` …) are byte-identical across model directories and so share one key;
a drop of superseded models without the diff made files of the kept models
unavailable on GIN ([the incident](VALIDATION.md#one-more-on-3-because-it-recurred)).
Check the kept models afterwards with `git annex find --not --in=gin`. Note
that after a repair the restored keys show up under the dropped models' paths too —
one key serves every path that references it, so that is not a failed drop.
