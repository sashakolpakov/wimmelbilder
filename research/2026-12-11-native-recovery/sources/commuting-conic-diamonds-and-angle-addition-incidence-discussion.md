# Two exact tests of coupled conic paths

This LOCAL static note checks two proposed extensions of [the correlated-square source](/tmp/correlated-private-squares-and-an-acquired-positive-native-glue-discussion.md), frozen at 12474 bytes, SHA256 13a7035266b0dc9cd73dab8e5c0ac6c9246ed143233cfcc0db7e64dc1c099e5e. Both use actual paid conic samples. Their apparent extra closures do not create a new independent private row. The ramified-sector co-reader independently checked the identities and conditional sign laws before this note was written.

Let N be odd, with factors 3 and 5 already removed. Sample a private uniform unit r, and independently sample uniform unit-coordinate points (x,y),(u,v) on the circle x^2+y^2=u^2+v^2=1 modulo N. The exact unit-algebra sampler and its polynomial rejection cost, at all odd prime powers, are those cited in the correlated-square source. Proper gcds may exit; conditional law statements refer to the counterfactual completed sampler that rejects nonunits.

## 1. The commuting diamond

Two actual paths, taking the x transition and then the u transition or taking them in the opposite order, have private vertex roots

    r_0=r,       r_1=rx,       r_2=ru,       r_3=rxu.

The edge complement roots can be taken as

    ry,       rxv,       rv,       ruy.

Publish only their squares. These public labels determine exactly the base squares R=r^2, X=x^2, U=u^2, Y=1-X and V=1-U. Conversely all published labels are determined by these base squares. Consequently the five base root signs r,x,y,u,v are independent uniform at each native prime, conditional on the full public label list.

In this five-dimensional binary incidence space, the vertex rows are

    r,       r+x,       r+u,       r+x+u,

and the complement rows are

    r+y,       r+x+v,       r+v,       r+u+y.

Their rank is five, so the eight output roots have exactly three incidence dependencies. In particular, writing A_i=r_i^2, the public diamond identity is

    A_0 A_3=A_1 A_2,

but its root identity is already

    r_0 r_3=r_1 r_2.

The private product over all four vertex roots equals the known public root A_0 A_3 exactly. Thus this cycle has zero incidence in the independent private signs. The two paths share one literal endpoint root; they did not acquire two independent roots of its square.

The positive ideal-line construction and carrier reuse from the earlier source may be applied edge by edge. Its exact determinant cochains follow the same incidence table, so this conclusion is not changed by retaining the actual positive metrics. Circle inversion (x,y) to (x,-y) only changes a known global sign and gives no new independent endpoint.

## 2. The angle-addition endpoints

Consider instead

    z_+=xu-yv,       z_-=xu+yv.

Let A=x^2 and B=u^2, so y^2=1-A and v^2=1-B. If the two endpoint squares C_+=z_+^2 and C_-=z_-^2 are also published, then

    C_--C_+=4xyuv,       z_+z_-=A+B-1.                           (1)

Hence publication discloses precisely the base sign product xyuv. The endpoint roots have a fixed public product. Their signs cannot be treated as independent new rows conditional on this larger transcript.

More explicitly, put s=xyuv, now public by (1). Since A and B are units,

    z_+=xu [1-s/(AB)],       z_-=xu [1+s/(AB)].                  (2)

On the unit-endpoint branch the bracketed factors are public units. Each endpoint is therefore a public unit multiple of the EXISTING product root xu. Its carrier norm and any principal rescaling transport that incidence. They do not add an independent private sign. Proper gcds of the brackets or A+B-1 are legitimate additional factor exits; globally zero endpoint cases are kept separate and are not unit rows.

There is also an exact public-only formulation of the missing operation. The unordered endpoint squares would be the roots of

    T^2-2[AB+(1-A)(1-B)]T+(A+B-1)^2,

whose discriminant is

    16 A(1-A)B(1-B).                                            (3)

Choosing those two roots from only A,B requires the very product root that the private-dependent endpoint publication in (1) revealed. The licensed unit modular norm sampler does not provide this quadratic root. This identifies the missing input for this particular candidate; it is not a general obstruction to other joint sources.

Both the commuting-path source and the angle-addition calculation are paid finite operations. Neither supplies a new odd-incidence norm dependency. The first closure is an exact seed cancellation; the second changes the conditional hidden-sign law by publishing a private-dependent product. No experiment, executable mathematical test, archive edit or Git operation was used.
