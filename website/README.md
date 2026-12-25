# Motoneuron website

The static site is in [public/](public/). The website uses the tagged model documentation so its release summary and technical links refer to the same snapshot. When featuring a new model release, update the release link, release-specific documentation links, and any affected descriptions together.

## Local preview

From the repository root, serve the public directory and open [localhost:8000](http://127.0.0.1:8000/).

```sh
python3.12 -I -B -X utf8 -m http.server 8000 --bind 127.0.0.1 --directory website/public
```

## Cloudflare Pages

The [Deploy website to Cloudflare Pages](../.github/workflows/deploy-website.yml) GitHub Actions workflow verifies the package and uploads `website/public` to the existing `motoneuron` project using Wrangler. It runs when a push to `main` changes the public website files or the workflow. To redeploy manually, open the workflow in GitHub Actions and select **Run workflow** from `main`.

The repository needs two GitHub Actions secrets. Set `CLOUDFLARE_ACCOUNT_ID` to the account that owns the Pages project. Set `CLOUDFLARE_API_TOKEN` to a token with **Account → Cloudflare Pages → Edit** scoped to that account. The Pages project's production branch is `main`.

[Live website](https://motoneuron.pages.dev/) · [Cloudflare Pages CI setup](https://developers.cloudflare.com/pages/how-to/use-direct-upload-with-continuous-integration/) · [Custom domains](https://developers.cloudflare.com/pages/configuration/custom-domains/)

## Homepage

The release section links to 0.12.0 and summarizes [MN01.3](../docs/RELEASE_0.12.0.md). The table is derived from the [per-profile decisions](../results/mn013/checks.json). The archived article and its citations stay with 0.11.0.

Both pages load `styles.css` and the homepage loads `explorer.js` with a version query such as `?v=4`. Raise the number on both pages whenever either file changes, so browsers do not combine a new page with a cached stylesheet.

The homepage opens with the release hero. Below it, a research synopsis of Experiments 02–04 is laid out as a short article: synopsis, introduction, model, methods, results, discussion and limits, measurements needed, data and reproduction, and references. Every number in it is taken from the experiment READMEs and result tables of the v0.11.0 tag; when an experiment record changes, update the article with it.

The hero is a conceptual illustration generated with OpenAI ImageGen and encoded as WebP. It also serves as the link-preview picture. The [Axon mark](public/motoneuron-mark.svg) appears beside the wordmark and in the browser tab, with a matching [64 px PNG fallback](public/neuron-icon.png).

The compartment diagram follows the [model description](../docs/MODEL.md#compartments-and-coupling). The Experiment 03 chart uses the `stmn2_mrna` values from the published [hourly courses](../experiments/tdp43-stmn2-recovery/results/courses.csv). Its time axis starts when production is halved at hour 24 of the protocol. It plots the sustained reduction branch and the restoration branch from hour 192 onward, when their shared history ends. The homepage shows it only when the interactive Figure 3 cannot load.

To render both figures into a new directory, use Python 3.12 with the [pinned dependencies](../requirements-lock.txt) from the repository root.

```sh
python3.12 -I -B -X utf8 website/build_figures.py --output outputs/homepage-figures
```

### Interactive hourly courses

Figure 3 of the homepage is drawn in the browser by [explorer.js](public/explorer.js) from [data/tdp43-courses.json](public/data/tdp43-courses.json). That file is extracted from the published hourly courses of [Experiment 04](../experiments/tdp43-nuclear-leak/results/courses.csv) (production ×0.5 and ×0.25, leak ×3 and ×10) and [Experiment 03](../experiments/tdp43-stmn2-recovery/results/courses.csv) (restored production). It keeps every hour for the first two days of a change and around the return at 192 h, and every third hour otherwise, rounded to six decimals. Values are the branch divided by its matched control, except the share of KCNQ2 RNA without exon 5. To rebuild it with the standard library alone:

```sh
python3.12 -I -B -X utf8 website/build_data.py --output outputs/homepage-data
```

Copy the resulting `tdp43-courses.json` to `website/public/data/` and update its manifest entry.

## Research library

The [research page](public/research/index.html) links each experiment to its protocol and saved numerical results. The paper list links to external publications and identifies preprints. It includes both studies cited in model documentation and newer studies relevant to the model’s questions.

The graphics in [public/figures/](public/figures/) are lossless WebP copies of the v0.11.0 archive’s figures. The source PNGs retain the original plots and labels. To regenerate a website copy from its source, use `cwebp -lossless INPUT.png -o OUTPUT.webp` with libwebp 1.6.0.

| Website figure | Original PNG |
| --- | --- |
| `kcnq2-2ns.webp` | [Experiment 02 at 2 nS](../experiments/tdp43-kcnq2-threshold/results/course_g2_release.png) |
| `kcnq2-5ns.webp` | [Experiment 02 at 5 nS](../experiments/tdp43-kcnq2-threshold/results/course_g5_release.png) |
| `stmn2-recovery.webp` | [Experiment 03](../experiments/tdp43-stmn2-recovery/results/figure.png) |
| `tdp43-nuclear-leak.webp` | [Experiment 04](../experiments/tdp43-nuclear-leak/results/figure.png) |
| `resting-plateau.webp` | [Resting plateau](../results/rest-plateau/rest_plateau.png) |
| `oxidant-pulse-recovery.webp` | [Recovery assessments](../results/rest-plateau/rest_recovery.png) |
| `resting-release-check.webp` | [Fresh release readouts](../rest/fresh_rest_readouts.png) |
