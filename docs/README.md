# Public showcase

`docs/` is a static site: a sky map of the 2,421 catalogue entries, a ledger of the 82 stars tested one by one, the control tests, and the open questions. It has no server code, no tracking and no outside requests.

## Turn on GitHub Pages

Pages is **not** enabled yet. A repository admin does this once, after this folder is on `main`:

1. Open <https://github.com/Foundation-0/exoplanets-frontier/settings/pages>.
2. Under **Build and deployment**, set **Source** to **Deploy from a branch**.
3. Under **Branch**, choose **`main`**, then the folder **`/docs`**, and press **Save**.
4. Wait for the `pages build and deployment` run to finish, then open <https://foundation-0.github.io/exoplanets-frontier/>.

Leave **Custom domain** empty. No Actions workflow, secret or token is needed. `docs/.nojekyll` tells Pages to serve the files as they are. If the organization blocks Pages, an organization owner has to allow it first; please do not work around that setting.

Once live, check that `assets/og.png` opens at its full address and paste the page link into a chat to see the preview. The share tags use the full address above, because share previews cannot use relative paths. If the address ever changes, edit it in `showcase/template.html` and rebuild. Everything else on the page uses relative paths.

To undo, set **Source** back to **None** on the same page, or choose **Unpublish site**.

## Where the numbers come from

`showcase/build.py` reads the committed files in `results/` and `CLAIMS.md` and writes `index.html`, `assets/sky.json` and `assets/figures/`. It does no analysis and uses no network. It stops if a result file does not match its SHA-256 in `results/convergence_certificates.json`, or if a file changes in a way that would make a sentence on the page untrue.

Edit `showcase/template.html`, not `index.html`. To rebuild:

```bash
python3 showcase/build.py
```

When `results/` or `CLAIMS.md` changes on `main`, put the new commit hash in `showcase/SOURCE_COMMIT` first, so source links point at the right version. To redraw the share image (needs Playwright with Chromium):

```bash
node showcase/render_og.cjs
```

To preview at the same path Pages will use:

```bash
mkdir -p /tmp/preview && ln -sfn "$PWD/docs" /tmp/preview/exoplanets-frontier && python3 -m http.server 8000 -d /tmp/preview
```

Then open <http://localhost:8000/exoplanets-frontier/>.

## Wording rules

- A remaining candidate is never called a planet. `CONFIRMED_ON_SCHEDULE` means a dip recurred on time, and the page says so.
- The only known planet shown is TOI-540 b, from [Ment et al. 2021](https://ui.adsabs.harvard.edu/abs/2021AJ....161...23M/abstract). Adding another needs a published source of that kind.
- Labels in code style are copied exactly from the result files. Results from unmerged pull requests are linked as claims and never change a status.

The typeface is Archivo, under the SIL Open Font License (`assets/fonts/OFL.txt`).
