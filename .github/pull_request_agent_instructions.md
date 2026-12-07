# Pull REQUEST AGENTS INSTRUCTIONS

- When creating a PR through the CLI or API, **strictly** follow this guidelines:
  - Keep the description under 150 words.
    - **state facts** and don't make anything up.
  - State what changed and why. Do not walk through the diff file by file.
  - Do not add headings, emoji, summary tables, or sections that are not in the PR template.
  - List only the tests you actually ran, with the command. If you ran none, say so.
    - You don't need to comment on CI tests.
  - Do not watch PRs, instead tell the user to engage with code review comments.
    - We highly acknowledge the use of agents when contributing code but prefer human interactions discussing code reviews.
  - Keep each PR to one change.
  - **AI assistance** (none, or which tool and for what):
    - Add this disclosure at the end of the PR comment.

- **Be mindful with the code reviewers:**

  - **Avoid unnecessary PRs, first check if there is already an open PR addressing the same issue, software or subworkflow**.
  - **Avoid opening multiple PRs in parallel**.
