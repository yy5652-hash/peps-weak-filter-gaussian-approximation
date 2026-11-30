# Weak filters preserve Gaussian local approximation of PEPS projectors at every support size

**Yi Yu**

Zenodo: [doi:10.5281/zenodo.24696348](https://doi.org/10.5281/zenodo.24696348) (version 1.0; all versions: [doi:10.5281/zenodo.24696347](https://doi.org/10.5281/zenodo.24696347))

Consider a projected entangled pair state on a finite graph of maximum degree at most $\Delta$, with a maximally entangled pair of arbitrary finite dimension on every edge and, at every vertex, an injective map whose Gram matrix has condition number at most $1+\eta$. Fixed product boundary vectors are allowed, and physical dimensions are arbitrary. We prove that if $\eta\Delta\le1/64$, the normalized rank-one projector $P$ on $N$ vertices satisfies \[ \inf_{K=K^\dagger\in\cL_k}\|P-K\|\le 2\exp\!\big[-b\,k^2/(\Delta N)\big]\qquad\text{for every }1\le k\le N, \] where $\cL_k$ is the span of operators acting on at most $k$ vertices, the norm is the operator norm, and $b>0$ is a universal constant. As a consequence, if arbitrary local measurements are made and each outcome receives a real score, with range at most one at every vertex, then the total score $S$ satisfies $\Pr(S\le a)\Pr(S\ge a+t)\le\exp[-bt^2/(4\Delta N)]$ for all $a$ and $t\ge0$, and has Gaussian tails of variance proxy $O(\Delta N)$ about its median and its mean. The proof dresses the Bell product by an explicit unitary path that turns it into the filtered vector and has quasi-local generators. It then runs the small-error quantum search algorithm of Buhrman, Cleve, de Wolf and Zalka over the commuting dressed edge tests, and truncates the resulting operator by its total support. This gives an all-support-size Gaussian estimate for weakly filtered PEPS on arbitrary bounded-degree graphs.

**Files**
- `PAPER_peps.pdf` and `PAPER_peps.tex`
- `anc/`: scripts, recorded outputs and SHA-256 checksums; see `anc/README.md` for the replay command.

**Review.** AI-assisted reviews only. GPT-6 Pro (OpenAI) and a Claude referee (Anthropic) reviewed the release version; their findings were applied in this version, and both confirmed the final changes. **There has been no human peer review.**

**AI use.** Anthropic Claude Code (Claude Opus 5.5) and OpenAI Codex (GPT-6.2) were used for derivations, scripts, checks and writing; OpenAI ChatGPT (GPT-6 Pro) for referee reports and literature checks; DeepSeek for applying the agreed referee edits. The author is responsible for the content.

**License.** The paper and the README files: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts and data in `anc/`: MIT (see `LICENSE`).
