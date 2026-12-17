name: Retry jobs that never got a runner

on:
  workflow_run:
    workflows:
      - "CI - version check, test, build"
      - "Release - publish to (Test)PyPI, create release, push Docker"
    types: [completed]

permissions:
  actions: write
  contents: read

jobs:
  retry:
    name: Re-run failed jobs
    # Only failed runs, and at most 3 attempts in total.
    if: >-
      github.event.workflow_run.conclusion == 'failure' &&
      github.event.workflow_run.run_attempt < 3
    runs-on: ubuntu-slim
    timeout-minutes: 5
    steps:
      - name: Re-run if a job failed without ever starting
        env:
          GH_TOKEN: ${{ github.token }}
          GH_REPO: ${{ github.repository }}
          RUN_ID: ${{ github.event.workflow_run.id }}
          ATTEMPT: ${{ github.event.workflow_run.run_attempt }}
        run: |
          # A job that never got a runner fails with no steps.
          # Real test failures have steps, so they are not retried.
          NEVER_STARTED=$(gh api --paginate \
            "repos/${GH_REPO}/actions/runs/${RUN_ID}/attempts/${ATTEMPT}/jobs" \
            --jq '.jobs[] | select(.conclusion == "failure" and (.steps | length) == 0) | .name')

          if [ -z "$NEVER_STARTED" ]; then
            echo "No runner-acquisition failures; nothing to retry."
            exit 0
          fi

          echo "Jobs that never started:"
          echo "$NEVER_STARTED"
          sleep 120   # give the runner pool a moment
          gh run rerun "$RUN_ID" --failed