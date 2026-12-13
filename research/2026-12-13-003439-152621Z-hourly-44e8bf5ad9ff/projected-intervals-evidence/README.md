# Exact sampling of projected intervals and boxes

Use standard-library Python 3. The interval and box dossiers have their own protocol, production program, checker, numerical results and review scope. Run each checker from its own directory.

```sh
python3 -B check.py | cmp - results.json
cd boxes
python3 -B check.py | cmp - results.json
```

The first production entry point accepts a binary-length semiprime, an interval length, a unit stride, an offset and a random source. It returns the site and branch diagnostics. Its proof also provides the orientation. The second program accepts an odd composite below 2^64, coordinate lengths for a Cartesian box and a random source. It directly returns a signed site and diagnostics in canonical box coordinates. Unit-stride changes in each coordinate can be applied to that site. The limits in the latter program come from its deterministic primality implementation. The arbitrary-bit theorem uses deterministic polynomial-time primality testing. Both programs receive only the modulus and the stated public box data; the separate checkers may use the known prime bases to grade an outcome.

The field-fiber projection removes functions of the full vector reduced modulo each single prime. It can treat a box whose complement is tiny. The coordinatewise tensor product of one-dimensional projections is a different operator with an immediate product sampler on box inputs. This experiment does not produce small supports of integral divisor relations from an unknown factorization.

The earlier geometry and the integer relation lattice are recorded in [The divisor-relation lattice of translated quadratics](https://github.com/sashakolpakov/wimmelbilder/tree/4641da1571ca19a282dee3fb107db89ad1b1ac5c). The two proof sections are preserved at their review pins. The stand-alone article restates them and supplies the byline, geometric motivation, references and the two-dimensional and three-dimensional experimental results.
