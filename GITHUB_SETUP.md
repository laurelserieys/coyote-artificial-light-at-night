# Publishing this repository — a walkthrough

Written for a first-time GitHub user. Your repository is
`coyote-artificial-light-at-night`, already connected to
`github.com/laurelserieys/coyote-artificial-light-at-night`.

---

## 1. Review the changes in GitHub Desktop

Open GitHub Desktop. The left panel lists every file that was added or changed; click
one and the right panel shows the differences line by line — green is added, red is
removed.

**Please actually read these before committing.** In particular:

- `Coyote_Config.R` — the three paths at the top are now the only machine-specific
  settings in the repository. Check they look right.
- One `<Area>_Covariate_Extraction.R` — confirm the consolidation kept everything.
- One `<Area>_Home_Ranges.R` — check the DOF-15 block at the bottom.
- `README.md` — two DOI placeholders still need filling in.

If something looks wrong, right-click the file and choose **Discard changes**, then say
what was wrong.

## 2. Commit

At the bottom left, type a summary in the **Summary** box:

```
Reorganize analysis code for publication
```

and, in the larger Description box:

```
- Consolidate 35 covariate extraction scripts into one per study area
- Replace all absolute paths with Coyote_Config.R
- Move shared helpers into Coyote_Functions.R
- Rename all scripts study-area-first
- Apply the DOF >= 15 criterion explicitly in all home range scripts
- Add README, covariate dictionary and expected data layout
```

Click **Commit to main**. The commit is still only on your computer.

## 3. Push

Click **Push origin** at the top. Now it is on github.com.

## 4. Keep it private until acceptance

On github.com, open the repository → **Settings** → scroll to **Danger Zone** →
**Change repository visibility** → **Make private**.

Reviewers who need access can be added under **Settings → Collaborators**, or you can
give the editor a private link under **Settings → General → Manage access**.

Make it public when the paper is accepted — Zenodo cannot archive a private repository.

## 5. Mint the DOI with Zenodo

*Ecological Applications* requires archived code with a DOI; a GitHub URL alone is not
sufficient, because a repository can be changed or deleted after publication.

1. Go to <https://zenodo.org> and sign in **with your GitHub account**.
2. Top-right menu → **GitHub**.
3. Find `coyote-artificial-light-at-night` in the list and switch the toggle **ON**.
   Zenodo now watches the repository for releases.
4. Back on github.com, open the repository → **Releases** (right-hand side) →
   **Create a new release**.
   - **Tag**: `v1.0.0`
   - **Title**: `Code for Serieys et al., coyote responses to artificial light at night`
   - **Description**: one or two sentences.
   - Click **Publish release**.
5. Within a few minutes Zenodo creates a snapshot and issues a DOI. Find it under the
   Zenodo **GitHub** page, where it appears as a badge.

**Order matters: switch the Zenodo toggle on *before* creating the release.** Zenodo
only archives releases made after the toggle is enabled. If you create the release
first, delete it and make a new one.

## 6. Put the DOIs in the paper and the README

Replace both `DOI to be added on acceptance` placeholders in `README.md`, then commit
and push again.

Suggested wording for the manuscript's availability statement:

> **Data and code availability.** All code used in this analysis is archived at Zenodo
> (DOI: 10.5281/zenodo.XXXXXXX) and developed openly at
> https://github.com/laurelserieys/coyote-artificial-light-at-night. GPS telemetry,
> home ranges and derived resource selection datasets are archived in the Dryad Digital
> Repository (DOI: 10.5061/dryad.XXXXXXX).

Check the journal's current author guidelines before submitting, as requirements change.

---

## Things worth knowing

**Do not move this folder into Dropbox.** Dropbox syncs the hidden `.git` folder while
git is writing to it, which corrupts repositories. Once pushed, GitHub is your backup.

**Committing is not publishing.** A commit is local; only **Push origin** sends it to
github.com. Nothing becomes public until the repository visibility is set to public.

**`.gitignore` keeps data out.** CSV, raster, shapefile and model-object extensions are
excluded, so you cannot accidentally commit a 500 MB dataset. GitHub rejects any file
over 100 MB regardless.

**If you need to undo the last commit**, in GitHub Desktop open the **History** tab,
right-click the commit and choose **Revert changes in commit**.

---

Author: Laurel Serieys
Assistance with repository preparation: Anthropic's Claude
