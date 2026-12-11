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

## Illustration

The hero is a conceptual illustration generated with OpenAI ImageGen and encoded as WebP. The favicon is a crop of the same image.
