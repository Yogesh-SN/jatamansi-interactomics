# Setting up the OpenAI API key for LLM extraction

The pipeline is already configured (`config/settings.yaml` → `llm.provider: "openai"`,
model `gpt-4o-mini`). You only need to create an API key and paste it into the
project `.env` file. **Do not paste the key in chat, email, or GitHub.**

## Step 1 — Create an OpenAI account (only if you don't have one)

1. Go to <https://platform.openai.com> and sign up / log in.
2. Note: this is the **API platform**, separate from ChatGPT. A ChatGPT
   subscription does **not** include API credits.

## Step 2 — Add API billing ($5 is plenty for this project)

1. In the left menu, open **Billing** (or go to <https://platform.openai.com/settings/organization/billing/overview>).
2. Click **Add payment method**, enter your card, then **Add credits** and buy
   **$5** (prepaid). Without credits, API calls return a quota error.
3. Optionally set a **monthly limit** under Billing limits (e.g. $10) so you can
   never be charged more than that.

Estimated cost: `gpt-4o-mini` is roughly $0.15 per 1M input tokens. Extracting
from a few hundred abstracts costs well under $1; even a few thousand is a few dollars.

## Step 3 — Create the API key

1. Open <https://platform.openai.com/api-keys>.
2. Click **Create new secret key**, give it a name like `phytochemical-pipeline`,
   and copy the key immediately — it starts with `sk-proj-` (or `sk-`) and is
   **shown only once**. If you lose it, create a new one.

## Step 4 — Paste the key into the project's `.env`

Open this file in any text editor:

```
phytochemical_database/.env
```

Find the line `OPENAI_API_KEY=` and paste your key after the `=`, like:

```
OPENAI_API_KEY=sk-proj-...your_key_here...
```

- No quotes, no spaces around `=`.
- Save the file. That's the whole configuration — no code changes needed.
- `.env` is in `.gitignore`; never commit or share it.

## Step 5 — Test it (1 minute)

From the `phytochemical_database` directory:

```bash
../.venv/bin/python main.py --plant "Withania somnifera" --stage extract --reextract
```

What should happen:

- Log line `Extraction provider: openai`
- One log line per article, e.g. `PMID 43196431: 3 compound-application record(s)`
- Compare against the earlier heuristic result (Withaferin A,
  anti-inflammatory + anticancer). The LLM should find those plus any
  compounds the heuristic missed (it is not limited to known plant compounds).

Then rebuild the final CSV with the new literature associations:

```bash
../.venv/bin/python main.py --plant "Withania somnifera" --stage integrate --skip-pubchem
```

## Troubleshooting

| Symptom | Fix |
|---|---|
| `OPENAI_API_KEY is not set` | Key not pasted, or pasted with quotes/spaces, or you ran from a shell where a stale empty variable is exported. Re-check `.env` line 1 assignment. |
| `401` / `Incorrect API key` | The key was truncated when copying, or you copied a *different* key. Create a fresh key and re-paste carefully. |
| `429` / quota / billing error | API credits exhausted or card declined. Add credits under Billing (Step 2). |
| `Extraction provider: heuristic` | `llm.provider` in `config/settings.yaml` is `auto`/`heuristic` and no key was found. It should say `openai` — check `.env` was saved in the `phytochemical_database/` folder (not `interactomics/`). |

## Switching providers later

Edit `llm.provider` in `config/settings.yaml` to `anthropic` or `ollama`,
paste the corresponding key in `.env` (or run Ollama locally), and re-run
extraction with `--reextract`. No other changes are needed.
