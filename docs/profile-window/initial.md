# Conditioning the two-target onset

Take a uniform L=floor(a m) superset for a>1, and interleave the
letters isolated at both targets as in #8210 §2. Given the incident
order let J be the first dependence at either sum. For each incident
prefix j let W_j indicate a matching profile. Then the joint event
of a tie and some defect at size k has conditional probability
Σ_{j≥J} W_j Hyp(L,U,k)[j]. Single-target analysis cannot freeze
these rare W_j at a fixed value.

Try replacing exact equality by a narrow band of width η√k at
cost O(η) after normalization, uniformly with the defect event.
Private first-family switches in #8210 §3 give a binomial smoothing
independent of both defects and all repeat marks. Over O(N^1/4)
steps the degree difference changes by o_P(√k) since the drift
cancels and the increment variance is O(N^1/4) by direct pair
counting. Double marks change with vanishing probability. Thus for
fixed η freeze the band event at the median, using the incident
prefix near m U/L so its indicator is independent of interleaving.
Use hypergeometric smoothing under this bounded tilt, then send η
to zero. Tightness follows from #8210 outer limits. This would give
Gaussian smoothing for the profile-conditioned transition even
without a uniqueness theorem for the incident-order distribution.
