# Pull REQUEST AGENTS INSTRUCTIONS

- When creating a PR through the CLI or API, **strictly** follow this guidelines:
  - Keep the description under 150 words.
  - State what changed and why. Do not walk through the diff file by file.
  - Do not add headings, emoji, summary tables, or sections that are not in the PR template.
  - List only the tests you actually ran, with the command. If you ran none, say so.
    - You don't need to comment on CI tests.
  - If you watch an open PR and reply in the comments:
    - be **concise** in your tone.
    - reply only to comments where you **certainly** know the answer.
    - **state facts** and don't make anything up.
  - Keep each PR to one change.
  - **AI assistance** (none, or which tool and for what):
    - Add this disclosure at the end of the PR comment.

- **Be mindful with the code reviewers:**

  - **Avoid unnecessary PRs, first check if there is already an open PR addressing the same issue, software or subworkflow**.
  - **Avoid opening multiple PRs in parallel**.
