# Assumptions and interpretations

This notebook records the motivating worldview separately from its benchmarks.
Experiments test one precise version of an idea at a time; a failed version does
not automatically settle every broader intuition.

## Epistemic categories

- **ESTABLISHED:** a known mathematical or physical result used as a benchmark.
- **INTERPRETATION:** a visual or conceptual reading of an established result.
- **SPECULATIVE:** an assumption or connection that has not been demonstrated.

## Working assumptions

1. **SPECULATIVE:** time is thought of primarily as progression. A mathematical
   definition of progression remains to be chosen.
2. **SPECULATIVE:** a scalar local progression value, tentatively called `tau`,
   may have directional relationships with surrounding points. Its units and
   relation to measured time have not been derived.
3. **INTERPRETATION / SPECULATIVE:** rest is imagined as balanced progression or
   momentum in many directions rather than absence of activity. Balanced null
   momenta give a useful established example; identifying physical rest with
   underlying progression remains a proposed connection.
4. **INTERPRETATION:** retain opposing directional contributions as part of the
   full state even when their net vector is zero. Cancellation of a first moment
   does not specify the whole distribution.
5. **SPECULATIVE:** differences in progression may appear as translation. No
   dynamics linking progression differences to velocity has been supplied.
6. **SPECULATIVE:** order or phase relationships among balanced directions may
   produce rotational structure. Establishing such structure is separate from
   establishing spin.
7. **INTERPRETATION / SPECULATIVE:** mass may be viewed as balanced directional
   momentum or progression. The null-momentum invariant provides a known
   mathematical comparison; a progression-based physical mechanism is open.
8. **INTERPRETATION:** spacetime may be visualized as a fluid-like medium for
   intuition and simulation. This visualization alone supplies no medium,
   constitutive law, or equations of motion.
9. **SPECULATIVE:** spatial variation or propagation of temporal differences may
   eventually be investigated for gravity-like behavior. This is a separate
   future branch, outside the seven planned experiments.
10. **PROJECT COMMITMENT:** these are intentional speculative assumptions. The
    purpose is to test explicit versions against benchmarks, rather than
    repeatedly replace their motivation with conventional interpretations.

## Established calibration and current scope

For a nonnegative directional momentum density `rho(n_hat)` per unit solid
angle, use `Q = (E/c, p)`, metric signature `(+---)`, and

```text
A = integral rho(n_hat) dOmega
B = integral rho(n_hat) n_hat dOmega
Q = (A, B)
(mc)^2 = A^2 - |B|^2
       = double_integral rho(n_hat) rho(n_hat_prime)
           [1 - n_hat dot n_hat_prime] dOmega dOmega_prime
```

**ESTABLISHED:** this is the invariant mass construction for a collection of
directional null four-momenta. The analytic equivalence is the user-provided
calibration result. Experiment 01 implements its numerical test independently
of later ideas. The [recorded calibration](../results/01_null_sphere_mass/runs/20260908T064539_900881Z/summary.json)
passes its declared analytic and convergence checks.

**INTERPRETATION:** reading that invariant as balanced directional activity.
**SPECULATIVE:** deriving the distribution from local progression, attaching
physical observables to its additional structure, or connecting that structure
to spin or gravity.

## Reporting outcomes

Record whether a tested construction **reproduces established physics**, **is
mathematically equivalent to known physics**, **fails**, **requires extra
assumptions**, or **produces an unresolved structure**. State the version tested,
the benchmark, the tolerance, and the evidence. Unrun experiments have no outcome.
