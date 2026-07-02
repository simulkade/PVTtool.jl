# Phase stability by Michelsen's tangent-plane-distance test.
#
# Two trial phases are grown from the feed: a vapor-like one and a liquid-like
# one. If either converges to a non-trivial composition (sum of trial mole
# numbers S > 1), the tangent plane dips below the feed and the mixture is
# unstable — it will split. If both collapse to the trivial (feed) solution, the
# single phase is stable.
#
# Returns a NamedTuple with a boolean `stable` and human-readable diagnostics,
# replacing the original integer flag vector.

_fug(eos, rule, mix, T, p, x, phase) =
    fugacity_coefficients(eos, rule, mix, T, p, x, phase) .* x .* p   # partial fugacities

# One trial-phase growth loop. `grow` maps (feed, K) to the trial mole numbers
# W and its sum S; `trial_phase`/`feed_phase` pick the EOS roots. Returns
# (:trivial | :nontrivial | :inconclusive, S).
function _trial(eos, rule, mix, T, p, feed_fug, trial_phase, grow;
                triv_tol, conv_tol, maxiter)
    z = mix.z
    K = wilson_k(mix.components, T, p)
    conv_err = trivial_err = Inf
    S = 1.0
    for _ in 1:maxiter
        (conv_err ≤ conv_tol || trivial_err ≤ triv_tol) && break
        W, S = grow(z, K)
        w = W ./ S
        trial_fug = _fug(eos, rule, mix, T, p, w, trial_phase)
        R = trial_phase === Vapor() ? feed_fug ./ trial_fug ./ S :
                                      trial_fug ./ feed_fug .* S
        K = K .* R
        conv_err = sum(abs2, R .- 1)
        trivial_err = sum(abs2, log.(K[K.>0]))
    end
    flag = trivial_err ≤ triv_tol ? :trivial :
           conv_err ≤ conv_tol ? :nontrivial : :inconclusive
    (flag, S)
end

# Map a trial's (flag, S) to a verdict. A non-trivial solution only signals an
# actual phase split when the trial-phase mole-number sum S exceeds 1 — that is
# Michelsen's tangent-plane condition (TPD < 0). Converging to a non-trivial
# composition with S ≤ 1 means no lower tangent was found, so the feed is stable
# in that direction. (The original reference reported "unstable" on *any*
# non-trivial convergence, which disagreed with the flash just above the bubble
# point; this criterion is consistent with it.)
_verdict(flag, S, split_tol) =
    flag === :trivial      ? :trivial :
    flag === :inconclusive ? :inconclusive :
    S > 1 + split_tol      ? :split : :nosplit

"""
    stability_test(eos, rule, mix; T, p, triv_tol, conv_tol, split_tol, maxiter)

Test whether the single-phase feed `mix.z` is stable at `T` [K], `p` [Pa], using
Michelsen's tangent-plane-distance test with a vapor-like and a liquid-like trial
phase. The feed is **unstable** if either trial converges to a non-trivial
composition whose mole-number sum `S` exceeds `1 + split_tol`.

Returns `(; stable, overall, vapor, liquid, SV, SL)`: `overall` is `:stable`,
`:unstable`, or `:inconclusive`; `vapor`/`liquid` are the per-trial verdicts
(`:trivial`, `:split`, `:nosplit`, or `:inconclusive`); `SV`/`SL` are the trial
sums.
"""
function stability_test(eos::EquationOfState, rule::MixingRule, mix::Mixture;
                        T, p, triv_tol = 1e-5, conv_tol = 1e-10,
                        split_tol = 1e-4, maxiter = 50)
    z = mix.z
    # Vapor-like trial: grow a vapor from the feed treated as liquid.
    feed_L = _fug(eos, rule, mix, T, p, z, Liquid())
    vflag, SV = _trial(eos, rule, mix, T, p, feed_L, Vapor(),
                       (z, K) -> (W = z .* K; (W, sum(W)));
                       triv_tol, conv_tol, maxiter)
    # Liquid-like trial: grow a liquid from the feed treated as vapor.
    feed_V = _fug(eos, rule, mix, T, p, z, Vapor())
    lflag, SL = _trial(eos, rule, mix, T, p, feed_V, Liquid(),
                       (z, K) -> (W = z ./ K; (W, sum(W)));
                       triv_tol, conv_tol, maxiter)

    vapor = _verdict(vflag, SV, split_tol)
    liquid = _verdict(lflag, SL, split_tol)
    overall = (vapor === :split || liquid === :split) ? :unstable :
              (vapor === :inconclusive || liquid === :inconclusive) ? :inconclusive :
              :stable
    (; stable = overall === :stable, overall, vapor, liquid, SV, SL)
end
