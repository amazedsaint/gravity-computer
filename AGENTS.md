# Keeping the research record coherent

For every merge, read the README, worked example, research guide, evidence ledger and paper as a new reader would. Rewrite the affected argument from its physical premises. Explain the observable first, derive it, give a concrete example, and show which downstream result uses it. Integrate new evidence where it changes the argument. Remove superseded claims and avoid release histories or references to other versions.

Keep the same physical assumptions, units and meanings of input and output across pages. State when an example switches models. Distinguish exact statements, certified intervals, sampled trajectories, engineering estimates and actual measurements. Include a control that can fail and the most important unresolved dependency. Review figures, interactive examples, commands and result files along with the prose.

Edit Markdown with a matching source in `tools/math-source` through its `.md.in` file. Follow `docs/Reproduction.md` to regenerate the published pages. Edit the paper in `paper/GravityComputer.tex` and run `python3 tools/publication.py --build` when the TeX or an included figure changes. Run `python3 tools/publication.py`, `python3 tools/math_pages.py` and `python3 tools/check_math.py` before merging. The automated checks cover selected consistency errors. They cannot judge whether a claim is physically supported or whether the narrative makes sense.

For research changes, update the relevant SDK code, reproducible experiment, raw evidence, tests, proofs where applicable and CI. Keep the research record free of private paths and infrastructure identifiers. Verify the tested tree on the target branch after merging.
