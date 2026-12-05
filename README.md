# Paper2Agent MCP Library

MCP (Model Context Protocol) servers for published research methods,
packaged by the **Paper2Agent** project. Each package in `packages/` wraps
one peer-reviewed method behind a uniform tool interface, so AI agents and
MCP clients can run real published methods directly.

> **Unofficial third-party packaging.** Paper2Agent is not affiliated with
> the methods' authors. Every package carries full attribution in its own
> README and NOTICE file: original paper (authors, journal, DOI), original
> code repository, and license. All scientific credit belongs to the
> original authors — if you use a method, cite their paper.

## Packages

| Package | Method | Journal | Tools |
|---|---|---|---|
| [lolalign](packages/lolalign/) | LoL-align protein structure alignment (Foldseek) | Nature Methods | 4 |

More packages are being added. Full library with reproduction reports:
**<https://paper2agent.top/?utm_source=github&utm_medium=readme&utm_campaign=paper2agent-mcp>**

## Install any package

```bash
uvx paper2agent-<method>-mcp
```

## Publishing

Each package is published to PyPI from this repository by
`.github/workflows/publish.yml` using PyPI Trusted Publishing (OIDC) —
no API tokens. Release tags use the form `<slug>-v<version>`.
