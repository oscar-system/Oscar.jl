# Toric Ideal Sheaves

The following constructors apply to normal toric varieties whose maximal cones
all have full dimension in the ambient lattice. This includes singular and
noncomplete varieties. For an affine variety defined by a cone `C`, use
`normal_toric_variety(C)` to obtain the required `NormalToricVariety`.

```@docs
ideal_sheaf(td::ToricDivisor)
ideal_sheaf(X::NormalToricVariety, I::MPolyIdeal)
ideal_sheaf(X::NormalToricVariety, tau::Cone)
```
