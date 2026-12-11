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

## Homepage figures

The hero is a conceptual illustration generated with OpenAI ImageGen and encoded as WebP. The favicon is a crop of the same image.

The compartment diagram follows the [model description](../docs/MODEL.md#compartments-and-coupling). The Experiment 03 chart uses the `stmn2_mrna` values from the published [hourly courses](../experiments/tdp43-stmn2-recovery/results/courses.csv). Its time axis starts when production is halved at hour 24 of the protocol. It plots the sustained reduction branch and the restoration branch from hour 192 onward, when their shared history ends.

To render both figures into a new directory, use Python 3.12 with the [pinned dependencies](../requirements-lock.txt) from the repository root.

```sh
python3.12 -I -B -X utf8 website/build_figures.py --output outputs/homepage-figures
```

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
