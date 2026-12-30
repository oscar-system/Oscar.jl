function produce_object_on_affine_chart(
  II::ToricIdealSheafFromCoxRingIdeal, U::AbsAffineScheme
)
  X = scheme(II)
  k = default_covering(X)[U]
  return _dehomogenize_to_chart(X, ideal_in_cox_ring(II), k)
end
