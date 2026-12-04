# Security policy

## Reporting a vulnerability

Please report suspected vulnerabilities privately, by email to david@sciomics.bio, not as a public issue. You will get an acknowledgement within 48 hours, and a timeline for a fix based on its severity.

A problem that lets one user of a shared dashboard see another user's data or results is treated as critical.

## Scope

- **The R package**, including the Shiny dashboard it serves (`run_dashboard()`).
- **The hosted dashboard.** Report problems you find there to the same address.

## Supported versions

Fixes go into the latest release. The hosted dashboard runs the latest release.

## How the dashboard keeps sessions apart

Each browser session has its own random identifier. The server reads it from the session cookie, never from a value the page sends. Background analyses are filed under that identifier, so one session cannot list, resume or cancel another's. The tests in `tests/testthat/test-session_isolation.R` check this. Uploaded data stays in the session that uploaded it, and goes when the session ends.
