# Motoneuron website

The static site is in [public/](public/). The website uses the tagged model documentation so its release summary and technical links refer to the same snapshot. When featuring a new model release, update the release link, release-specific documentation links, and any affected descriptions together.

## Local preview

From the repository root, serve the public directory and open [localhost:8000](http://127.0.0.1:8000/).

```sh
python3.12 -I -B -X utf8 -m http.server 8000 --bind 127.0.0.1 --directory website/public
```

## Cloudflare Pages

In the Cloudflare account that manages `motoneuron.ai`, create a Pages project by importing `osmirnoff02-cloud/motoneuron` from GitHub. Give the Cloudflare GitHub app access to this repository.

| Setting | Value |
| --- | --- |
| Production branch | `main` |
| Framework preset | None |
| Root directory | Repository root |
| Build command | Leave blank |
| Build output directory | `website/public` |

After the production deployment is available at its `pages.dev` URL, add `motoneuron.ai` in the Pages project's **Custom domains** tab. Verify that the domain is active and loads over HTTPS.

[Git integration](https://developers.cloudflare.com/pages/get-started/git-integration/) · [Custom domains](https://developers.cloudflare.com/pages/configuration/custom-domains/)

## Illustration

The hero is a conceptual illustration generated with OpenAI ImageGen and encoded as WebP. The favicon is a crop of the same image.
