Direct-SCF outputs in this folder (2026-11-18) were made WITH the clean-rebuild rule (one full
Fock rebuild once max|FPS-SPF| has converged but |dE| has not; see direct_hartreefock.f90).
Valinomycin takes 24 cycles; without the rule it did not converge in 50 cycles, because the incremental
energy drifts down by about 2e-8 Eh per build. The paper gives a footnote on this.
