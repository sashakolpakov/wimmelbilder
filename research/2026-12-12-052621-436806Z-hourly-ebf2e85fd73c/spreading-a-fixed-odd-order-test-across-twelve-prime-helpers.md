# Spreading a fixed odd-order test across twelve prime helpers

On the same twelve public semiprimes, one class draw from each of twelve prime-twisted fields split nine inputs. Twelve draws from the first field alone had split three. Spreading the draws produced fewer relations and fewer splitting draws in total, while reaching six additional inputs. The two strategies each used 144 class draws and the same 144 fixed-exponent tests. Finding the helpers cost 400 prime probes in the spread arm and 31 in the first-helper arm.

## Paired design

The input list and earlier prime-arm outcomes were known. Before generating any new outcomes, we fixed the helper order, seeds, sample counts, stopping conditions, and later group-diagnostic caps. The protocol SHA-256 is `6a73795ad9f56114567ba5ebd8327bb4473ba0b9a9e2ca123e9e8e7d294c1b1d`. The file `freeze.json` also binds the primary programs and four source files, including the original per-draw records. The earlier experiment supplies the comparison arm. [Frozen follow-up protocol](protocol.txt) · [Earlier twelve-input experiment](https://github.com/sashakolpakov/wimmelbilder/blob/e317e7104510d53343f1031c21eaed7ee93ab25d/research/2026-12-12-051945-746338Z-hourly-ac41f6eca7c5/one-fixed-odd-order-test-on-twelve-fresh-semiprimes.md).

For each \(N\), test primes \(\ell>3\) in ascending order for coprimality, \((\ell/N)=-1\), and the original three allowed residues modulo eight. The new arm takes one canonical reduced form in the field of discriminant \(D=\operatorname{disc}(\mathbb Q(\sqrt{-\ell N}))\) for each of the first twelve eligible primes. In both arms the first helper uses the exact same first form, public key, terminal and gcd record. Distinct deterministic streams, each keyed by \(N\) and \(\ell\), generate the eleven additional draws. The form sampler has the exact uniform class law with independent random bits. The recorded run uses pinned pseudorandom seeds. The new scanner receives only \(N\). It keeps every prime probe, all accepted draws, and the tests after the first split.

The exponent \(E\) is the odd part of \(\operatorname{lcm}(1,\ldots,1000)\). For the sampled class \(g\), set \(B=2\operatorname{bitlength}(|D|)+8\) and test \(h^E=1\) on the public odd-order key \(h=g^{2^B}\). When the test passes, repeatedly square \(g^E\) and apply the ambiguous-form gcd test to the last nonidentity element if one exists. This is one exponent test in both arms. Choosing the first twelve eligible primes is a practical rule on these fixtures. The all-input theorem uses a different helper acquisition procedure. [One-relation factor criterion](https://github.com/sashakolpakov/wimmelbilder/blob/4ce8aa1ea66c199d18b0d8bf624ba57a4a7ff41e/research/2026-12-12-051607-613134Z-hourly-f22c64c9d8fa/one-public-odd-order-relation-after-an-effective-prime-twist.md).

## Results

In each outcome column the first number counts verified relations and the second counts individual draws returning a proper factor of \(N\). The last column lists every helper that split the input in the spread arm. The per-input factor unions themselves appear in the replay data.

| Input | Bits | Fixed, relations / splits | Spread, relations / splits | Splitting helpers in spread |
|---:|---:|---:|---:|:---|
| 175674564248723 | 48 | 12 / 11 | 5 / 5 | 5, 13, 19, 67, 97 |
| 209477389952009 | 48 | 0 / 0 | 1 / 1 | 71 |
| 184578607050307 | 48 | 0 / 0 | 1 / 1 | 149 |
| 197135467717351 | 48 | 0 / 0 | 2 / 1 | 67 |
| 259857296668243 | 48 | 12 / 10 | 2 / 1 | 5 |
| 194371673179553 | 48 | 0 / 0 | 2 / 2 | 53, 101 |
| 12221923525298337127 | 64 | 0 / 0 | 0 / 0 | — |
| 16811179393341315443 | 64 | 0 / 0 | 0 / 0 | — |
| 13237336019365085533 | 64 | 0 / 0 | 1 / 1 | 41 |
| 12976013480875952737 | 64 | 0 / 0 | 1 / 1 | 7 |
| 14545589449231660627 | 64 | 12 / 5 | 2 / 1 | 11 |
| 14309684676357286589 | 64 | 0 / 0 | 0 / 0 | — |
| **All draws** | | **36 / 26** | **17 / 14** | |

At 48 bits the fixed and spread strategies split two and six of the six inputs respectively. At 64 bits they split one and three of six. The input-level pairing gives six spread-only, zero fixed-only, three both, and three neither. No preprocessing gcd split any fixture. The 17 spread relations gave 16 nonidentity terminals and 14 splitting draws. The fixed arm gave 33 nonidentity terminals and 26 splitting draws from 36 relations. Both strategies completed all twelve assigned draws on all twelve inputs. The numbers of raw form proposals were 10,169 fixed and 9,927 spread. The arms therefore charged the same number of accepted draws and exponent tests, while incurring different helper-search and proposal costs. On the 64-bit input 14545589449231660627, the shared first draw gave a relation without a factor, and the new arm split it at helper 11.

## How much of the result is attributable to the field?

For uniform \(g\) in a fixed field's class group \(G\), \(h\) is uniform in its odd subgroup. Thus the probability of the fixed-exponent relation is exactly \(1/|G_{\rm odd}^{E}|\). To examine the role of field selection we locked the 12 primary run files before attempting any group computations. All 144 spread fields were distinct. The twelve old first fields occur among them. No diagnostic influenced a sampling, stopping or factor decision.

For every observed nonidentity \(h^E\), we obtained a proposed order from a separate group computation, then proved the element order \(m\) by verifying \((h^E)^m=1\) and \((h^E)^{m/r}\ne1\) for every prime \(r\mid m\). Integer ideal-lattice multiplication and a separate PARI form-power check agree on all 276 distinct draw positions across the two arms, counting each shared draw once. On the 127 unsuccessful spread fields these **proved element orders** range from 61 to 7,878,751,781. Each divides the corresponding full image size. The field-level probability of the exponent passing is consequently at most \(1/m\), and at most \(1/61\) on each of these 127 fields. An identity on a single tested form gives only the trivial lower bound one for its field's image size.

We also ran PARI's `quadclassunit` with a two-second cap per field. For its reported cyclic invariant factors \(n_i\), let \(a_i\) be their odd parts. The resulting image size is \(\prod_i a_i/\gcd(a_i,E)\). The computation finished on all 144 fields. It gave size one on precisely the 17 fields with observed relations. In every other field its proposed image size equalled the independently proved order of the one observed image element. Those identifications of the **full group image size** depend on GRH. An independent job running `bnfinit` followed by full `bnfcertify` timed out on every field under the joint one-second cap. No stronger unconditional assertion about the full image was inferred from that agreement. [PARI class-group documentation](https://pari.math.u-bordeaux.fr/dochtml/html/Quadratic_number_fields_and_binary_quadratic_forms.html) · [PARI certification FAQ](https://pari.math.u-bordeaux.fr/faq).

The larger input coverage in the spread arm coexists with fewer total factors because many fixed-arm factors were repeated splits of the same three integers. This comparison measures those two helper schedules on a reused panel. It leaves the success probability on a fresh input distribution, and the cost of acquiring an odd-order relation for all inputs, open.

## Reproduction

The public package includes the old records, the frozen scanner, all new prime, class and gcd records, and both checks. The independent replay rebuilds helper lists, seeded form choices and proposal counts, then uses primitive multiplication of integral quadratic-ideal lattices for every new key, exponent test, terminal and gcd. The post-lock group computations have machine-dependent timeouts. The exact recorded element-order certificates can be checked directly without rerunning timed group certification. [Reproduction commands](reproduction.md) · [Per-input replay and factor unions](replay.json) · [Post-lock field diagnostics](mechanism.json).
