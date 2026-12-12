# One periodic address report

The registered fixed-pad suite uses Python 3 and python-flint. Run `python3 -B check.py` from this directory and compare standard output with results.json. The sampler is in hard_sampler.py. It returns a dictionary with either a hard label or a verified proper divisor. The optional semiprime argument assumes the named promise and completes the exact label. Its two optional caps belong to the grader; default calls have neither cap.

The imports address_base.py and periodic.py are shipped beside the checker. The first is the unchanged random-prime-pad implementation and supplies retained-ticket and weighted floor-sum routines. The second supplies exact scan boundaries. Seeds reproduce the tested random tickets. As in other reference implementations in this archive, a mathematical uniform binary ticket refers to the ideal independent-bit law.

The committed-frequency subdirectory has its own prespecified protocol and checker. From that directory run `python3 -B check.py`; its output matches its own results.json. The standalone import dependencies are colocated for both replay commands. Its large cases charge the actual number of gcd candidates.
