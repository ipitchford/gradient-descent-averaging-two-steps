# Provenance

- **Scholarly creator:** Anonymous (the standing Evidence Press attribution).
- **Publisher and repository maintainer:** Evidence Press.
- **How it was produced:** the question was taken from Luner and Grimmer's paper, and the proofs, the verification programs, the numerical experiments and the paper were developed with substantial AI assistance on 20 December 2026. The four-step obstruction in one dimension (Theorem 2) was found by a follow-up AI-assisted investigation after an unreleased draft had stated Conjecture 1 for each fixed dimension; the conjecture is now stated in the dimension-free form. A separate AI model reviewed the argument and the programs adversarially in three rounds, the third on Theorem 2 and the restated conjecture; a further AI-assisted review, in the style of a journal referee panel, was made of the whole paper and its revision. Every finding was checked against the proof and the programs before acting on it; `CHECKS.md` records each proof obligation, its treatment and its negative controls.
- **Human review:** none. This is not peer reviewed and not formalised in a proof assistant.
- **Inputs used:** the published and public works cited in the paper. No data sets. No unpublished manuscripts other than the public working draft and the public progress record cited in the paper.
- **Computing environment:** an Apple-silicon Mac; CPython 3.13.5 with SymPy 1.14.0 and mpmath 1.3.0; Z3 5.1.0. See `REPLAY_RECEIPT.md`. Research CI replays the quick mode on Linux.
