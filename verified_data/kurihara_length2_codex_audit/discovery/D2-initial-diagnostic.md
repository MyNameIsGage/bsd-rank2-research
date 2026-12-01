The three initial launches stopped before arithmetic because `fold` is a PARI built-in function name. The stderr diagnostic was “variable name expected: fold(l,m,L,z,S)”. Renaming the routine to `foldcoeffs` changes no mathematical input. Each retry uses the same preregistration and time limit.

The first corrected D2b pass received a GP stack-growth warning from ellan. The wrapper treated it as an error and did not retain a mathematical result. The retry starts with an 800 MB GP stack under the same timeout.
