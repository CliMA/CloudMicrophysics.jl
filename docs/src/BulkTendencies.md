# Bulk Tendencies

## Linearized average tendencies

The microphysics tendency of the condensate species $q = (q_{\mathrm{lcl}}, q_{\mathrm{icl}}, q_{\mathrm{rai}}, q_{\mathrm{sno}})$ is

```math
\frac{dq}{dt} = F(q),
```

where $F$ is the sum of the instantaneous rates $S_p$ of the individual processes $p$.

Some of these rates are stiff, especially those of depletion processes such as evaporation, sublimation and melting.
To improve stability and allow larger time steps,
  the tendency is averaged over the model time step with a linearized implicit formulation,
  which approximates $F(q)$ locally by a linearized tendency:

```math
\frac{dq}{dt} \approx M q + e,
```

with the matrix $M$ and the vector $e$ constructed from the rates $S_p$.

The model time step is divided into `nsub` equal substeps.
Each substep:

1. Computes the rates $S_p$ at the current state and builds $M$ and $e$ from them by the donor-based linearization.
2. Takes a backward Euler step of the linearized tendency system for $q$.
3. Derives from its result two limiters: $\alpha$ for the vapor budget and $f$ for the heating rate (and the per-donor factors $f_k$ based on $f$).
4. Solves the same system again, with the limiters applied.
5. Checks the realized heating and the condensate growth of the second step, and scales the tendencies uniformly by $g$
   if a bound is still exceeded.
6. Updates the temperature from the latent heat of the change in $q$.

The average tendency is the net change of $q$ over the model time step divided by its length.
The following sections describe each part.

### Donor-based linearization

Each process moves mass from a donor species, the species that loses mass, to a receiving species at the rate $S_p$.
The linearization writes each rate according to its donor and receiver:

| Donor      | Receiver   | Linearized rate       | Entries                                                                            |
| ---------- | ---------- | --------------------- | ---------------------------------------------------------------------------------- |
| condensate | condensate | $D\,q_{\text{donor}}$ | $-D$ in $M_{\text{donor},\text{donor}}$, $D$ in $M_{\text{receiver},\text{donor}}$ |
| condensate | vapor      | $D\,q_{\text{donor}}$ | $-D$ in $M_{\text{donor},\text{donor}}$                                             |
| vapor      | condensate | $S_p$, constant       | $S_p$ in $e_{\text{receiver}}$                                                      |

Here $D \ge 0$ is the decay coefficient of the donor.
The vapor is not part of $q$, so a loss to the vapor has no entry for its receiver, and a gain from the vapor enters $e$.

A sink of a species therefore takes the form

```math
\frac{dq}{dt} = -D q,
```

which corresponds to an exponential decay over the substep and keeps the species non-negative in the implicit step.

The decay coefficients $D$ and the sources in $e$ are computed from the state at the start of each substep and are held constant over it.

### Kinds of processes

The 1-moment processes are of three kinds.

- Transfers between two condensate species, such as accretion, autoconversion, melting and freezing.
  A transfer from $q_{\text{donor}}$ to $q_{\text{receiver}}$ at the rate $S \ge 0$ contributes
  ```math
  \frac{dq_{\text{donor}}}{dt} = -S, \qquad \frac{dq_{\text{receiver}}}{dt} = S,
  ```
  and its donor is $q_{\text{donor}}$, with
  ```math
  D = \frac{S}{q_{\text{donor}}}.
  ```

- Exchanges between the vapor and a condensate species $q_{\text{cond}}$ in either direction, such as rain evaporation and snow deposition and sublimation.
  An exchange at the rate $S$, positive from the vapor to $q_{\text{cond}}$, contributes $dq_{\text{cond}}/dt = S$, and the vapor changes by $-S$.
  A gain ($S \ge 0$) has the vapor as its donor and adds $S$ to $e_{\text{cond}}$.
  A loss has $q_{\text{cond}}$ as its donor, with
  ```math
  D = \frac{-S}{q_{\text{cond}}}.
  ```

- Relaxations of the cloud condensate toward equilibrium: the condensation and evaporation of cloud liquid, and the deposition and sublimation of cloud ice.
  A relaxation contributes the same tendency as an exchange, but enters the linearized tendency through its transfer over the substep, as described in the next section.

In the linearized substep the four exchanges with the vapor (the two relaxations, rain evaporation and snow deposition or sublimation) are replaced by their transfers over the substep, computed together by the joint relaxation of the section after next, or one process at a time with the option described there.

A donor with a content below `floatmin / eps` of its number type has $D = 0$, which keeps the division in the range of the numbers: the smallest quantity that the step derives from a content is the fraction $\epsilon$ of it, so above this limit no mean, transfer or residue of the step is a subnormal number. $D$ is at most the largest finite number.

### Relaxation of the cloud condensate

The scheme computes the rate of a relaxation as $S = (q^\star - q_{\text{cond}})/\tau$, with the relaxation timescale $\tau$, where $q^\star = q_{\text{cond}} + S\tau$ is the condensate that the relaxation approaches.
The rate $S$ includes two corrections, so $q^\star$ includes them as well: the latent heat of the phase change reduces the supersaturation that relaxes, through the factor $\Gamma = 1 + (L/c_p)\,dq_{\mathrm{sat}}/dT$, and evaporation or sublimation cannot remove more condensate than exists, so $q^\star \ge 0$.

The transfer over the substep is the time average of the relaxation, see [MorrisonMilbrandt2015](@cite) Appendix C:

```math
\Delta q = S\,\tau\,\bigl(1 - e^{-\Delta t/\tau}\bigr)
         = S\,\Delta t\,\varphi(\Delta t/\tau), \qquad
\varphi(x) = \frac{1 - e^{-x}}{x}.
```

The substep never crosses $q^\star$ for any $\Delta t/\tau$, and the instantaneous rate is recovered for $\Delta t \ll \tau$.
A gain ($\Delta q \ge 0$) adds $\Delta q / \Delta t$ to $e_{\text{cond}}$.
A loss ($\Delta q < 0$) adds $-D$ to $M_{\text{cond},\text{cond}}$, with

```math
D\,\Delta t = -\ln\left(1 - \min\left(\frac{|\Delta q|}{q_{\text{cond}}},\ 1 - \epsilon\right)\right),
```

with the machine epsilon $\epsilon$. This decay removes exactly $|\Delta q|$ when acting alone (a transfer of the whole pool leaves the fraction $\epsilon$ of it), keeps $q \ge 0$ when combined with the other sinks, and, unlike a plain $S/q$ decay, does not remove all the condensate when $\tau \ll \Delta t$.
This matters when $\tau$ is a few seconds (e.g. `PrescribedIceNumber` with a large prescribed ice number concentration), where treating the instantaneous rate as a constant over the substep produced a deposition/sublimation flip-flop.

---

## Joint relaxation of the vapor-driven phase changes

### One process

Condensation on cloud liquid, rain evaporation and deposition on cloud ice and snow draw on the same vapor, and the latent heat of each moves the saturation the others relax toward.
Write the excess of the vapor over the saturation specific content of a phase as

```math
\delta = q_v - q_{\mathrm{sat}},
```

over liquid ($q_{\mathrm{sat,liq}}$) for cloud liquid and rain, over ice ($q_{\mathrm{sat,ice}}$) for cloud ice and snow.
For a single process acting alone, with the rate $S$ of the process, the vapor changes by $dq_v/dt = -S$ and the temperature by $dT/dt = (L/c_p)\,S$, so the excess decays as

```math
\frac{d\delta}{dt} = \frac{dq_v}{dt} - \frac{dq_{\mathrm{sat}}}{dT}\frac{dT}{dt}
                   = -\left(1 + \frac{L}{c_p}\frac{dq_{\mathrm{sat}}}{dT}\right) S
                   = -\Gamma\,c\,\delta = -\frac{\delta}{\tau}, \qquad \frac{1}{\tau} = \Gamma\,c,
```

where $S = c\,\delta$ defines the coefficient $c$ of the process and $\Gamma = 1 + (L/c_p)\,dq_{\mathrm{sat}}/dT$.
For cloud liquid and cloud ice the rate is $S = \delta/(\tau_p \Gamma)$ with the process timescale $\tau_p$, so $c = 1/(\tau_p \Gamma)$ and the excess relaxes on $\tau_p$.
For rain and snow the 1-moment rates are linear in $\delta$ but have no timescale, so $c = S/\delta$ is evaluated once per substep (zero when $|\delta|$ is below a round-off tolerance).
With $\delta_0$ the excess at the start of the substep, the solution is $\delta(t) = \delta_0 e^{-t/\tau}$, its average over the substep and the transfer of the process are

```math
\bar\delta = \frac{1}{\Delta t}\int_0^{\Delta t} \delta(t)\,dt = \delta_0\,\varphi(\Delta t/\tau), \qquad
\Delta q = c\,\bar\delta\,\Delta t,
```

and for cloud liquid and cloud ice $c\,\bar\delta\,\Delta t = S\,\tau_p\,(1 - e^{-\Delta t/\tau_p})$, the transfer of the previous section.

### Liquid and ice together

When several processes act on the same vapor, each changes the excess the others see, through the vapor it takes and through its latent heat.
Below the triple point the saturations over liquid and over ice differ, so there are two excesses, $\delta_l = q_v - q_{\mathrm{sat,liq}}$ and $\delta_i = q_v - q_{\mathrm{sat,ice}}$, separated by

```math
\Delta s = q_{\mathrm{sat,liq}} - q_{\mathrm{sat,ice}}, \qquad \delta_i = \delta_l + \Delta s,
```

positive below the triple point and negative above it.
With $c_l = c_{\mathrm{lcl}} + c_{\mathrm{rai}}$ and $c_i = c_{\mathrm{icl}} + c_{\mathrm{sno}}$ the summed coefficients of the two groups, the vapor uptake of all four processes and their heating give

```math
\frac{d\delta_l}{dt} = -\Gamma_l c_l\,\delta_l - \Gamma_{il} c_i\,\delta_i, \qquad
\frac{d\delta_i}{dt} = -\Gamma_i c_i\,\delta_i - \Gamma_{li} c_l\,\delta_l,
```

where $\Gamma_l$ and $\Gamma_i$ are the factors of the single-process case with $L_v$, $q_{\mathrm{sat,liq}}$ and $L_s$, $q_{\mathrm{sat,ice}}$, $\Gamma_{il} = 1 + (L_s/c_p)\,dq_{\mathrm{sat,liq}}/dT$ is the latent heat of the ice processes acting on the liquid saturation, and $\Gamma_{li} = 1 + (L_v/c_p)\,dq_{\mathrm{sat,ice}}/dT$ the latent heat of the liquid processes acting on the ice saturation.
Substituting $\delta_i = \delta_l + \Delta s$ into the first equation,

```math
\frac{d\delta_l}{dt} = A - \frac{\delta_l}{\tau}, \qquad
\frac{1}{\tau} = \Gamma_l c_l + \Gamma_{il} c_i, \qquad
A = -\Gamma_{il} c_i\,\Delta s,
```

where $A$ is the constant forcing of the ice processes on the liquid excess (liquid evaporating while ice deposits, the Wegener-Bergeron-Findeisen process) and $\tau$ the combined timescale.
The average excesses over the substep and the transfers are

```math
\bar\delta_l = A\tau + (\delta_{l,0} - A\tau)\,\varphi(\Delta t/\tau), \qquad
\bar\delta_i = \bar\delta_l + \Delta s, \qquad
\Delta q_k = c_k\,\bar\delta_k\,\Delta t,
```

with $\bar\delta_l$ for cloud liquid and rain and $\bar\delta_i$ for cloud ice and snow; sinks are clamped to their pools.
For a phase that is a sink at the start of the substep and on average, $c$ is lowered to the scheme's pool-bounded rate per unit excess, $\min(c, S/\delta)$, and the averages are evaluated again; a phase whose average excess turns positive within the substep (its pool exhausted, deposition starting) is not bounded.
So a small cloud in air much drier than its water content evaporates at the scheme's rate $S$ for $\Delta t \ll \tau$, and a residue left by complete evaporation cannot hold the air below ice saturation.
With `TemperatureDependent` cloud ice formation, deposition and sublimation have different timescales; where the average excess over ice has the other sign than the initial one (cloud liquid evaporating into air that is subsaturated over ice), the cloud ice coefficient is that of the direction of the average excess, and the averages are evaluated again.
With a single liquid process $c_i = 0$ gives $A = 0$ and $1/\tau = \Gamma_l c_l$, the single-process result.
The code integrates the equation for the phase with the larger $\Gamma c$, which makes a single active process of either phase exact, and recovers the other excess from $\Delta s$.
The average never crosses the equilibrium $A\tau$, so the transfers cannot overshoot the joint saturation for any $\Delta t/\tau$.
$\Delta s$, the $\Gamma$ factors and the coefficients are held at their start-of-substep values.

The four transfers solved this way enter the linearization as `JointVaporTransfer` terms: a positive $\Delta q$ is a source $\Delta q/\Delta t$ in $e$, a negative one the matched decay of the previous section.

For comparison runs, the option `vapor_relaxation = PerProcessVaporRelaxation()` of
`Microphysics1MOptions` (default `JointVaporRelaxation()`; a model configuration choice
that the host exposes like the other process options) leaves the per-process terms of the
previous section in place ($S\,\tau_p\,(1 - e^{-\Delta t/\tau_p})$ for the cloud
condensates, the implicit decay or constant source of an exchange for rain and snow)
under the same limiters. With several fast processes on the same excess that branch
alternates between substeps: on the glaciating-updraft test state it deposits 1.30 K
worth of ice, sublimates 0.43 K back and re-deposits 0.42 K in three consecutive 40 s
substeps, with the step heating 6 % below the converged value, where the joint form
deposits 1.37 K once and stays on ice saturation.

Accuracy with `PrescribedIceNumber` and an ice number of $5\times10^8$ m$^{-3}$
($\tau_{\mathrm{icl}} \ll \Delta t$), as asserted by the tests: with three substeps a
glaciating updraft and a Wegener-Bergeron-Findeisen cloud end on ice saturation
within 2 % with the step heating within 2 % of a finely substepped reference; a
liquid pool that evaporates, freezes and feeds deposition ends on ice saturation
within 2 % with the ice gain within 15 % of the reference and the net heating, a small
residual of the deposition heating and the evaporation cooling, within 2 % of their
size; a single 40-180 s substep stays within 6 % of saturation, and when a
pool is exhausted within it part of the heating is deferred to the next substep.
When a coefficient changes during the substep (cloud ice growing from a very small
pool while the liquid holds the vapor at liquid saturation) the error is that of
holding it at its initial value, about 10 % of the step's deposition per 60 s substep
in the test case.

Pools are not tracked within the substep, as in P3, and the coefficients are held at
their start-of-substep values. Three differences from a finely resolved integration
follow: a pool that depletes within the substep keeps supplying vapor at its initial
rate, since the pool bound above acts only when it is active at the start (in the test
case of an evaporating liquid pool feeding stiff deposition the ice gain is 7 % high);
the rain and snow coefficients likewise do not see the depletion of their pools (a
300 s substep that evaporates half of 2 g/kg of rain at 50 % relative humidity leaves
0.75 g/kg against 0.90 g/kg resolved, and within 2 % of the resolved value at 60-180 s);
and the split of a deposition between cloud ice and snow follows the initial coefficient
ratio, while the total vapor uptake and heating agree. The vapor limiter of the section
after next removes the deposition that a pool exhausted within the substep could not feed.

---

## Linearized implicit solve

A substep of width $\Delta t$ starts from the species $q^n$ and solves
the linearized tendency implicitly for the species $q^{n+1}$ at its end:

```math
\frac{q^{n+1} - q^n}{\Delta t} = M_{\mathrm{coll}}\, q^{n+1} + M_{\mathrm{phase}}\, \mathrm{diag}(f_k)\, q^{n+1} + \alpha f\, e ,
```
where $M = M_{\mathrm{coll}} + M_{\mathrm{phase}}$ is split into the collision and conversion decays $M_{\mathrm{coll}}$
(autoconversion, accretion, shedding, which move mass within a phase) and the phase-change decays $M_{\mathrm{phase}}$
(evaporation and sublimation, and the transfers between a liquid and an ice species: freezing, melting, riming),
$\alpha \le 1$ limits the vapor sources,
$f \le 1$ limits the heating from the phase changes, and
$\mathrm{diag}(f_k)$, with $k$ over lcl, icl, rai, sno, holds the per-donor factors derived from $f$.
The limiters are described in the next section.
The step is taken twice.
The first step uses $\alpha = f = 1$ and $f_k = 1$; its result gives the realized transfers and heating from which the limiters are computed.
The second step applies them: the vapor sources are scaled by $\alpha f$,
and in $M$ the decays of the terms that change phase are scaled per donor.
The result of the second step advances the substep.

```math
\left(I/\Delta t - M_{\mathrm{coll}} - M_{\mathrm{phase}}\, \mathrm{diag}(f_k)\right) q^{n+1} = \alpha f\, e + q^n/\Delta t,
```
and the average tendency over the substep is

```math
\overline{\dot{q}} = g \frac{q^{n+1} - q^n}{\Delta t},
```
where $g \le 1$ is a uniform scaling factor applied when a bound is still exceeded after the second step.

Over the substep,
  a transfer moves mass at the rate $g\,D\,q^{n+1}_{\text{donor}}$,
  with the additional factor $f_k$ of its donor if the transfer changes phase.
An exchange or a relaxation moves mass at the rate $g \left(\alpha f\, e_{k} - f_{k}\,D\,q^{n+1}_k \right)$,
  where $e_k$ is its entry in $e$.
These rates sum to the average tendency $\overline{\dot{q}}$,
  and `LinearizedAverageVerbose` returns their average over the substeps.

---

## Vapor and latent heating limiters

Two quantities are not part of the linear solve: vapor and temperature.
Vapor is diagnosed based on the other tracers $q_v = q_{\mathrm{tot}} - \sum_k q_k$.
Change of the temperature is based on the solved phase changes
```math
\Delta T_1 = \frac{
    L_v \left(\Delta q^1_{\mathrm{lcl}} + \Delta q^1_{\mathrm{rai}}\right) +
    L_s \left(\Delta q^1_{\mathrm{icl}} + \Delta q^1_{\mathrm{sno}}\right)
}{c_p},
```
where $\Delta q^1_k = q^1_k - q^n_k$ is the mass transfer of species $k$ in the first backward Euler step
  (the superscript $1$ marks the first of the two backward Euler steps of the substep; $q^{n+1}$ is its end),
$L_v$ and $L_s$ are the reference latent heats and $c_p$ the dry-air specific heat of the substep temperature update,
so the fusion heat of freezing and melting is included.
Two factors are derived from it, $\alpha$ for the vapor and $f$ for the heating,
and the step is taken a second time with them.

### Vapor limiter

Vapor transfers relax the vapor toward the saturation over the phase of their condensate.
In other words, the phase changes can bring the vapor down, at most,
  to the lower of the liquid and ice saturation specific contents evaluated at the temperature at the end of the substep
  (i.e. including the change caused by the latent heat released).
The solved vapor can end below this limit when the vapor sources
  were computed assuming more vapor than the substep provides:
  the joint relaxation sizes a deposition on the evaporation or sublimation of the other phase
  (liquid evaporating while ice deposits), and that supply is then
  (i) clamped to its condensate pool,
  (ii) or shared with the other sinks of that pool in the implicit step
  (liquid taken by freezing instead of evaporating), while the deposition is not reduced.
With $q_{\mathrm{sat},\min}$ the lower of the two saturation specific contents, and
  $\Delta T_1$, $q^1_v$ the temperature change and the vapor after the first backward Euler step,
  the vapor shortfall is
```math
  \Delta q_{\mathrm{gap}} = q_{\mathrm{sat},\min} + \frac{dq_{\mathrm{sat},\min}}{dT}\,\Delta T_1 - q^1_v .
```
The vapor taken by the sources is
```math
  \Delta q_{\mathrm{src}} = \sum_k e_k\,\Delta t ,
```
where $e_k$ are the vapor sources of the linearized tendency.
The sources are scaled by
```math
  \alpha = \max\!\left(0,\; 1 - \frac{\Delta q_{\mathrm{gap}}}{\Gamma_{\min}\,\Delta q_{\mathrm{src}}}\right)
  \quad \text{if } \Delta q_{\mathrm{gap}} > 0 \text{ and } \Delta q_{\mathrm{src}} > 0, \text{ else } \alpha = 1 ,
```
(the second condition only avoids the division by zero when there are no sources; in the code a source sum below one ulp of the saturation content counts as zero)
where $\Gamma_{\min} = 1 + (L/c_p)\,dq_{\mathrm{sat},\min}/dT$,
  with the latent heat of the phase of the lower saturation and the same reference $L$ and dry-air $c_p$ as in $\Delta T_1$,
  so that the scaled sources leave the vapor on the floor.

Removing the fraction $1 - \alpha$ of the sources returns
  $(1 - \alpha)\,\Delta q_{\mathrm{src}}$ of vapor and
  lowers the saturation by $(\Gamma_{\min} - 1)(1 - \alpha)\,\Delta q_{\mathrm{src}}$
  through the heating it removes,
  so with this $\alpha$ the vapor ends exactly on the lower saturation at the corrected temperature.
The limiter only reduces sources.
In subsaturated air without vapor sources $\alpha = 1$ and the evaporation and sublimation sinks act unchanged; the limiter does not raise the vapor to saturation.
Vapor above the upper saturation is not limited either, as it will be removed by the
  sources of the next substep and poses no positivity risk.

### Latent heating limiter

The heating of the first step after applying the vapor limiter is equal to

```math
\Delta T_\alpha = \Delta T_1 - (1 - \alpha)\,
    \frac{
      L_v \left(e_{\mathrm{lcl}} + e_{\mathrm{rai}}\right) +
      L_s \left(e_{\mathrm{icl}} + e_{\mathrm{sno}}\right)
    }{c_p}\,\Delta t,
```
and $\Delta T_{\max}$ = `max_latent_heating_rate` × $\Delta t$ is the allowed temperature change per substep
  (ClimaParams `microphysics_max_latent_heating_rate`, K/s, default 2 K per minute; `inf` disables the limiter, the value must be positive).
The bound is on a rate, so it does not vanish as $\Delta t \to 0$: it is a modelling choice that keeps one substep from heating or cooling
  the host model by more than the bound, and the default is meant to be active in production, where it stays inactive in ordinary conditions.
The tests of the relaxation itself disable it to compare against unlimited references.

Then the heating limiter takes the form of
```math
f = \min\!\left(1, \frac{\Delta T_{\max}}{|\Delta T_\alpha|}\right), \qquad
f_k = \frac{f\,(1 + D^{\mathrm{coll}}_k \Delta t)}{1 + D^{\mathrm{coll}}_k \Delta t + (1 - f)\,D^{\mathrm{phase}}_k \Delta t} ,
```
where $D^{\mathrm{phase}}_k$ is the sum of the decays of the terms of donor $k$ that change phase
and $D^{\mathrm{coll}}_k$ the sum of its other decays, the column sums of $-M_{\mathrm{phase}}$ and $-M_{\mathrm{coll}}$.
The formula for $f_k$ arises from scaling the realized backward Euler transfer of the donor by $f$,
  and not just its coefficient: a weaker decay leaves a larger pool at the end of the step, so $f_k \le f$,
  with equality when $f = 1$ or when the donor has no phase-change decay.

In the second backward Euler step the vapor sources are scaled by $\alpha f$
and the phase-changing decays of each donor by $f_k$; the collision and conversion decays are not scaled.

### Uniform scaling

After the second backward Euler step, with $\Delta q^2_k = q^{n+1}_k - q^n_k$ its transfers, $\Delta T_2$ the
corresponding heating, $\Delta q_{\mathrm{cond}} = \sum_k \Delta q^2_k$ the condensate
growth and $q^n_v = \max(0, q_{\mathrm{tot}} - \sum_k q^n_k)$ the initial vapor,

```math
g_T = \min\!\left(1, \frac{\Delta T_{\max}}{|\Delta T_2|}\right), \qquad
g_v = \frac{q^n_v}{\Delta q_{\mathrm{cond}}} \text{ if } \Delta q_{\mathrm{cond}} > q^n_v, \text{ else } 1, \qquad
g = \min(g_T, g_v), \qquad
\overline{\dot{q}} = g\,\frac{q^{n+1} - q^n}{\Delta t} .
```

The uniform factor $g$ covers the edge cases the above limiters miss
  (pools that refill each other)
  and bounds the condensate growth by the vapor available.
With the implicit decays keeping every pool non-negative,
  no tracer can become negative in a substep however stiff the processes are.
Heating and the vapor budget are linear in the tendencies, so both bounds are met exactly by this one factor,
  which keeps the substep at two backward Euler steps.
Because the heating limiter bounds a rate, it acts per substep: with fine substeps it can engage during the fast
  initial part of a relaxation that is below the bound when averaged over a longer substep.
Negative species are clamped to zero on input.

---

## Exponential substep

The option `substep_solver = ExponentialSubstep()` of `Microphysics1MOptions` (default
`BackwardEulerSubstep()`) replaces the backward Euler steps of the last two sections by the
solution in time of the linearized tendency over the substep,

```math
\frac{dq}{dt} = M q + \alpha\, e, \qquad
q(\Delta t) = e^{\Delta t M} q^n + \Delta t\, \varphi_1(\Delta t M)\, \alpha\, e, \qquad
\bar q = \varphi_1(\Delta t M)\, q^n + \Delta t\, \varphi_2(\Delta t M)\, \alpha\, e ,
```
with $\varphi_1(z) = (e^z - 1)/z$, $\varphi_2(z) = (e^z - 1 - z)/z^2$ and $\bar q$ the mean of
the species over the substep. A donor with the decay $D$ keeps $e^{-D\Delta t}$ of its pool, where
the backward Euler step keeps $1/(1 + D\Delta t)$ (37% against 50% at $D\Delta t = 1$, 5% against
25% at $D\Delta t = 3$).

The solve uses the block structure of $M$ (see [Sparse 4×4 structure](@ref) below). The cloud species are integrated
exactly, with the exponential of their $2\times 2$ block and its $\varphi$ functions
(`ExponentialIntegrators.metzler_2x2_exp_phi1_phi2`). The precipitation species are integrated
exactly with the transfer from the cloud species at its mean rate over the substep,
$M_{pc}\,\bar q_c$, as a constant source. The species then change by
$q^{n+1} - q^n = \Delta t\,(M \bar q + \alpha e)$: a transfer moves mass at the rate
$D\,\bar q_{\text{donor}}$, each transfer removes from its donor what it adds to its receiver,
and all species stay non-negative.

The decay matched to a negative vapor transfer $\Delta q$ of a pool $q$ is the one that removes
$|\Delta q|$ under exponential decay when acting alone,
$D = \ln\!\big(q / (q + \Delta q)\big)/\Delta t$. It exceeds the rate per unit mass,
$-\Delta q/(q\,\Delta t)$, by the depletion of the pool within the substep, and a transfer that
is the whole pool has the decay $-\ln(\epsilon)/\Delta t$, which leaves the fraction $\epsilon$ of
the pool. The decays of the sinks of the joint relaxation are therefore bounded. The evaporation of cloud liquid or cloud ice that the scheme bounds by the pool,
$S = -q/\tau$, decays at most at $(\bar\delta/\delta)/\tau$, the decay of the rate
$S\,\bar\delta/\delta$ that the joint relaxation holds. Rain evaporation and snow sublimation,
whose rates fall more slowly than their mass, decay at most at 5/4 of their rate per unit mass,
$-\tfrac54\,c\,\bar\delta/q$, with the coefficient $c$ and the averaged excess $\bar\delta$ of
the joint relaxation.

The limiters use that the solution is linear in the sources and in the initial species:

- The vapor limiter scales the sources by $\alpha$ as above; the solve with the scaled sources
  reuses the matrix functions and gives the species $q_\alpha$ and their heating $\Delta T_\alpha$.
- The latent heating limiter ends the substep at
  ```math
  q^{n+1} = f\, q_\alpha + (1 - f)\, q_0, \qquad f \le \min\!\left(1, \frac{\Delta T_{\max}}{|\Delta T_\alpha|}\right),
  ```
  where $q_0$ is the end of the substep without phase changes (the transfers within a phase
  only: autoconversion, accretion), which does not heat. The realized transfer of every
  term that changes phase is $f$ times that of the solve with $\alpha$, and the heating is
  $f\,\Delta T_\alpha$: the bound holds also for pools that feed each other, to the rounding
  of the species in $\Delta T_\alpha$. The species are a convex combination of two
  non-negative states.
- The mass that each species loses to the vapor is bounded by what its decay removes from its
  initial pool alone, $q^n_k\,(1 - e^{-D^{\mathrm{vap}}_k \Delta t})$ with $D^{\mathrm{vap}}_k$ the decay
  of species $k$ to the vapor; the mass beyond the bound stays in the species. A pool that its
  vapor exchange empties has a fast matched decay, which would also take what other species
  add to the pool within the substep (rain from autoconversion in subsaturated air) and leave
  the vapor above saturation. The bound applies in both solves, so the vapor limiter sees
  the vapor that the bounded sinks leave.
- The factor $f$ also bounds the gain of the condensate by the vapor available.

!!! details "Accuracy in a box"

    Test cases (`test/bulk_step_accuracy_tests.jl`): seven states (warm rain, evaporating
    rain, condensation onset, mixed phase, melting snow, ice cloud with snow, all four species),
    steps of 10 s to 600 s in $n$ substeps, against 20,000 substeps. The error of a step is the
    largest species error relative to the largest species change; the table gives its median, mean
    and maximum over the 42 cases, with the limiters active.

    | $n$ | Backward Euler | Exponential |
    |:--- |:--- |:--- |
    | 1 | 0.096, 0.119, 0.439 | 0.047, 0.074, 0.310 |
    | 2 | 0.051, 0.064, 0.271 | 0.014, 0.030, 0.170 |
    | 3 | 0.032, 0.045, 0.194 | 0.009, 0.021, 0.116 |
    | 8 | 0.013, 0.018, 0.083 | 0.003, 0.008, 0.045 |

    The gain is largest where decays dominate (melting snow, ice cloud with snow) and absent where
    the vapor relaxation dominates, which both solvers integrate with the same averaged excess.
    Both solvers are first order in $n$: the error that remains is that of the linearization held
    over the substep, since collection rates also depend on the receiver.

---

## Cell step with sedimentation

`coupled_step(Microphysics1Moment(), constraint, mp, tps, ρ, T, w, q_tot, q, S_in, D_sed, Δt)`
(or its alias `coupled_step_1m(constraint, ...)`) advances the species of
one grid cell over a step with the microphysics and the sedimentation through the cell acting
together. Sedimentation enters as two rates per species: the inflow $S_{\mathrm{in}}$ from above
[kg/kg/s] and the decay $D_{\mathrm{sed}}$ by fall-out through the bottom face of the cell [1/s],
the fall speed over the depth of the cell. The linearized tendency of the exponential substep
becomes

```math
\frac{dq}{dt} = \left(M - \mathrm{diag}(D_{\mathrm{sed}})\right) q + \alpha\, e + S_{\mathrm{in}} ,
```
which the same solve integrates in time. The step returns the species $q^{n+1}$ at its end, the
mass $q_{\mathrm{out}} = D_{\mathrm{sed}}\,\bar q\,\Delta t$ that leaves the cell, with $\bar q$ the mean of
the species over the step, and the temperature change $\Delta T$ of the phase changes:

```math
q^{n+1} - q^n = S_{\mathrm{in}}\,\Delta t - q_{\mathrm{out}} + \Delta q_{\mathrm{mp}} ,
```
where $\Delta q_{\mathrm{mp}}$ is the change by the microphysics; the vapor changes by minus its
sum. With $S_{\mathrm{in}} = D_{\mathrm{sed}} = 0$, the step is the exponential substep with the
thermodynamics of `constraint`. The step is taken once per call.

- **Rates.** The process rates are evaluated at the means of the species over the step under
  sedimentation alone, $q^n \varphi_1(-D_{\mathrm{sed}}\Delta t) + S_{\mathrm{in}}\,\Delta t\,
  \varphi_2(-D_{\mathrm{sed}}\Delta t)$, with the vapor of the start of the step. A species that
  enters an empty cell takes part in the processes of the step: rain that falls into
  subsaturated air evaporates in the step in which it arrives. A host with a subgrid
  distribution of the cloud condensate or a precipitation fraction applies them to the
  species and inflows that it passes.
- **Vapor sinks.** The transfer of a species to the vapor is bounded by the pool
  $q_{\mathrm{pool}} = q^n + S_{\mathrm{in}}\Delta t$, the mass that is in the cell at the start of
  the step or enters it. The decay matched to a transfer $\Delta q < 0$ is
  ```math
  D\,\Delta t = -\frac{q_{\mathrm{pool}}}{\bar q_{\mathrm{sed}}}
      \log\left(1 - \min\left(\frac{-\Delta q}{q_{\mathrm{pool}}},\ 1 - \epsilon\right)\right) ,
  ```
  with $\bar q_{\mathrm{sed}}$ the mean of the species under sedimentation alone, at which the
  rates are evaluated, and the machine epsilon $\epsilon$. The logarithm is the decay that removes the
  transfer from the pool in a box; a transfer of the whole pool leaves the fraction $\epsilon$ of it. The factor in front accounts for the sedimentation: on average over the step, the cell
  holds $\bar q_{\mathrm{sed}}$ of the pool. For a transfer that is small against the pool, the
  decay is $-\Delta q / (\bar q_{\mathrm{sed}}\,\Delta t)$, the rate of the transfer per unit of the
  mean content, so a cell of a steady rain shaft evaporates at the rate of the scheme also
  where the step is many times the fall time through the cell. When acting alone with the
  sedimentation, the decay removes at most the transfer. The mass that a decay $x = D\,\Delta t$ does
  not remove is $q_{\mathrm{pool}}$ times the mean of $e^{-x s}$ over the mass, with $s$ the fraction of
  the step that a parcel spends in the cell; its logarithm is convex in $x$ with the slope
  $-\bar q_{\mathrm{sed}}/q_{\mathrm{pool}}$ at $x = 0$, so it is at least
  $q_{\mathrm{pool}}\,e^{-x \bar q_{\mathrm{sed}}/q_{\mathrm{pool}}} = q_{\mathrm{pool}} + \Delta q$, the mass
  that the transfer leaves. The decay removes at least 0.88 of the transfer for transfers of
  up to 0.3 of the pool, and at least 0.77 of it for all transfers (measured for sedimentation
  decays of up to $10^6$ per step and inflows of up to 40 times the start content). The bound of the last
  section keeps the mass that a species loses to the vapor within its transfer where other
  species feed the species; the mass that it returns stays in the species, and
  $q_{\mathrm{out}}$ is the fall-out of the solve before the return. For a decay of a rate of
  the scheme (rain and snow with `PerProcessVaporRelaxation`), the bound is the mass that the
  decay removes from the pool in a box. The bounds of the decays of the joint relaxation (last
  section) use the rates per unit of the mean content at which they are evaluated: the
  matched decay of a cell of a steady rain shaft exceeds the rate per unit mass by up to 16%,
  below its bound.
- **Thermodynamics.** `constraint` is `FixedDensityEnergy()` for a grid cell of a model with
  density and energy as prognostic variables (isochoric heat capacity, latent heats of the
  internal energies, $dq_{\mathrm{sat}}/dT$ at fixed density) or `FixedPressureEnthalpy()` for a
  subdomain at the pressure of its environment (isobaric heat capacity, latent heats of the
  enthalpies, $dq_{\mathrm{sat}}/dT$ at fixed pressure). It sets the factors $\Gamma$ of the
  evolution of the vapor excess and the temperature change
  ```math
  \Delta T = \frac{L_{vl}\,\Delta q_{\mathrm{liq}} + L_{vi}\,\Delta q_{\mathrm{ice}}}
                   {c + \Delta c_l\,\Delta q_{\mathrm{liq}} + \Delta c_i\,\Delta q_{\mathrm{ice}}} ,
  ```
  with $\Delta q_{\mathrm{liq}}$ and $\Delta q_{\mathrm{ice}}$ the changes of liquid and ice by
  the microphysics and $\Delta c$ the heat capacities of the condensed phases minus that of the
  vapor. It is the temperature change at fixed internal energy and density, or at fixed
  enthalpy and pressure. The rates of the scheme keep their own factor: a cloud phase change
  has the rate $1/(\tau\,\Gamma)$ per unit excess with the $\Gamma$ of the non-equilibrium scheme.
- **Limiters.** The vapor limiter, the bound on the heating and the bound on the gain of the
  condensate act on $\Delta q_{\mathrm{mp}}$, with the blend of the last section.
- **Melt.** The melting ends where it has cooled the cell to freezing. The excess
  $\theta = T - T_{\mathrm{freeze}}$ is taken to follow $d\theta/dt = -\nu\theta - r$, with $\nu\theta$
  the cooling rate of the melting, which falls with $\theta$ from its rate at the start of the
  step, and $r$ the cooling rate of the exchanges with the vapor, which act at their initial
  rate until they have cooled the cell by as much as their transfers over the step do. The
  melting cools the cell by at most $\theta$, and the mass that it may melt bounds the decays of
  the ice species in closed form. Exchanges that warm the cell enter with $r = 0$, so the
  bound holds where the limiters scale their warming. Exchanges with the vapor that cool the
  cell can take it below freezing. All rates have the gate of the start of the step,
  $T \ge T_{\mathrm{freeze}}$.

!!! details "Accuracy of the cell step"

    Test cases (`test/microphysics_solvers/cell_step_1m_tests.jl`): 27 cells (the seven states of the box test and two
    states of snow melting 0.5 K above freezing, each without sedimentation, with inflow and
    fall-out of a deep cell, and with the fall-out of a shallow cell), steps of 10 s, 60 s and
    300 s in $n$ steps, against 4000 steps. The error is the largest error of a species or of an
    outflow relative to the largest species change or outflow; the table gives its median, mean
    and maximum over the 81 cases.

    | $n$ | `FixedDensityEnergy` | `FixedPressureEnthalpy` |
    |:--- |:--- |:--- |
    | 1 | 0.054, 0.101, 0.919 | 0.033, 0.089, 0.855 |
    | 2 | 0.018, 0.033, 0.226 | 0.018, 0.029, 0.171 |
    | 4 | 0.009, 0.016, 0.090 | 0.009, 0.014, 0.090 |

    The largest errors are those of the snow that melts at 70% relative humidity 0.5 K above
    freezing in a step of 60 s or more: the evaporation cools the cell below freezing within the
    step, where the collected rain freezes, and one step holds the rates of its start.

    The same statistics over 200 cells spread over densities of 0.3 to 1.3 kg/m³, temperatures of
    235 K to 300 K, relative humidities of 50% to 110%, species of $10^{-7}$ to $10^{-3}$ kg/kg,
    decays of $10^{-4}$ to $4 \times 10^{-2}$ 1/s of rain and snow (a hundredth of them for the
    cloud species) and inflows of $10^{-8}$ to $10^{-6}$ kg/kg/s of rain and snow, each cell with
    one step width of 10 s to 600 s:

    | $n$ | `FixedDensityEnergy` | `FixedPressureEnthalpy` |
    |:--- |:--- |:--- |
    | 1 | 0.144, 0.244, 3.19 | 0.128, 0.244, 3.39 |
    | 2 | 0.045, 0.112, 2.33 | 0.044, 0.112, 2.16 |
    | 4 | 0.019, 0.058, 1.00 | 0.019, 0.055, 0.98 |

    The errors above 1 are those of two kinds of cells. In subsaturated cells with precipitation
    and a little cloud condensate, the joint relaxation lets the cloud condensate relax the
    vapor beyond its pool, and one step of about 100 s or more evaporates a fraction of the
    precipitation that the reference evaporates (in the cell with the largest error, a fifteenth
    of the snow that sublimates in the reference). In cold supersaturated cells without cloud ice,
    the deposition of one step goes to the cloud ice, most of which the reference converts to
    snow within the step.

    Melt: for 1 g/kg of snow and 0.1 g/kg of rain at 0.1 K, 0.5 K and 2 K above freezing, relative
    humidities of 70%, 90% and 100%, steps of 60 s and 300 s, and four settings of the sedimentation
    (none, the two of the table, and a snow inflow of $5 \times 10^{-6}$ kg/kg/s), one step melts
    between 51% less and 11% more than the reference (median 10% less over the 144 cases):

    - In saturated air 0.5 K or more above freezing, the melted mass is within -3% to +8% of the
      reference, except with the snow inflow at 0.5 K and a step of 300 s, where it is up to 47%
      less: the bound holds the rates of the start of the step, and the reference melts the snow
      that arrives.
    - In saturated air 0.1 K above freezing, the cooling of the melting drives condensation,
      which warms the cell and is not part of the bound: a step of 60 s melts 3% to 17% less
      than the reference, and a step of 300 s up to 51% less.
    - In subsaturated air, the evaporation takes part of the cooling to freezing: one step
      melts 2% to 35% less at 0.5 K (median 23% less), 8% to 38% less at 0.1 K, and between 14%
      less and 11% more at 2 K.

    Steady rain shaft: rain falls through a cell at $D_{\mathrm{sed}} = 1/15$ 1/s (10 m/s through
    150 m) in air at 50% relative humidity and 283 K, with the inflow that keeps its content steady
    under the fall-out and the evaporation rate $E$ of the scheme. The steps are 1 s to 600 s, up
    to 40 times the fall time through the cell. With $x$ the ratio of $E\,\Delta t$ to the mass
    that saturates the cell with its latent cooling:

    - With 0.01 g/kg of rain ($x \le 0.08$), a cell evaporates $E\,\Delta t$ within 4% with
      `JointVaporRelaxation` and within 8% with `PerProcessVaporRelaxation`.
    - With 1 g/kg of rain, $x = 1.5$ at 600 s. The joint relaxation evaporates the rain at its
      rate per unit of the vapor deficit, which the evaporation fills: the cell evaporates
      $E\,\Delta t\,\varphi_1(-x)$ within 1%, which is $0.53\,E\,\Delta t$ at 600 s, and ends at a
      relative humidity of 82%. With `PerProcessVaporRelaxation`, the rain evaporation has no
      feedback of the vapor: the cell evaporates $0.98\,E\,\Delta t$ and ends 22% above saturation
      at fixed density.

---

## Cloud conversion for implicit transport solves

A host that transports cloud condensate implicitly, such as an updraft equation with entrainment
and vertical advection, can include the fast sources of the cloud condensate in that solve.
`prepare_cloud_conversion` returns the source of one cloud phase in one cell as an affine function
of the cloud content $q$ at the end of the step, and `realize_cloud_conversion` returns the
increments of the precipitation and of the frozen cloud liquid that the solved content implies.
The split covers the exchange of vapor with all four species, both autoconversions, the accretion
of cloud liquid by rain and of cloud ice by snow, and the freezing of cloud liquid. Melting, the
collisions across phases, and sedimentation stay in the cell step, which takes the parameters of
`without_cloud_conversion`.

Let $q_0$ be the cloud content after transport alone, and $\delta$ the vapor excess of that state
over the saturation of the phase. Over a step, the cloud phase gains the condensation
$\Delta t\,c_{\mathrm{cloud}}\,\delta^+$ at the excess $\delta^+$ of the end of the step, and loses to
autoconversion at the rate $r_a\,(q - q_{\mathrm{thr}})$ and to accretion and freezing at the rate
$r_o\,q$. With the condensation measured from the transported state, the excess at fixed pressure
and enthalpy satisfies the backward Euler balance

```math
\delta^+ = \delta_{\mathrm{eff}} - \Gamma \left(\beta\,q - q_0 - \Delta t\,r_a\,q_{\mathrm{thr}}\right)
           - \Delta t \left(\Gamma\,c_{\mathrm{precip}} + r_w\right) \delta^+ , \qquad
\beta = 1 + \Delta t\,(r_a + r_o) ,
```

where $c_{\mathrm{precip}}$ is the coefficient of the exchange of the precipitation of the same phase with the
vapor. In the liquid pass at or below freezing, the deposition on cloud ice and snow draws on the
same vapor, as in the joint relaxation above (the Wegener-Bergeron-Findeisen process). With the
coefficients $c_{\mathrm{icl}}$ and $c_{\mathrm{sno}}$ of the two depositions per unit excess over
ice, the deposition takes up $\Delta t\,(c_{\mathrm{icl}} + c_{\mathrm{sno}})\,(\delta^+ + \Delta s)$
and acts on the saturation over liquid through $\Gamma_{il}$, which gives

```math
r_w = \Gamma_{il}\,(c_{\mathrm{icl}} + c_{\mathrm{sno}}) , \qquad
\delta_{\mathrm{eff}} = \delta - \Delta t\,r_w\,\Delta s .
```

The ice pass solves the deposition itself and returns its increments; there, $r_w = 0$ and
$\delta_{\mathrm{eff}} = \delta$. Eliminating $\delta^+$ gives the source of the cloud content,

```math
S(q) = s - r\,q , \qquad
r = k\,(1 + \Delta t\,r_o) + r_o + (1 + \Delta t\,k)\,r_a , \qquad
s = k\,q_{\mathrm{eq}} + \frac{\Delta q_{\mathrm{in}}}{\Delta t} + (1 + \Delta t\,k)\,r_a\,q_{\mathrm{thr}} ,
```

with the relaxation rate
$k = c_{\mathrm{cloud}}\,\Gamma / (1 + \Delta t\,(\Gamma\,c_{\mathrm{precip}} + r_w))$ and the equilibrium
$q_{\mathrm{eq}} = q_0 + \delta_{\mathrm{eff}}/\Gamma$, limited to the water available to the phase.
Where the vapor deficit exceeds the cloud content ($q_{\mathrm{eq}} < 0$ before the limit), the
limit at zero removes the sink $k\,|q_{\mathrm{eq}}|$. It enters $r$ as the rate
$\min(c_{\mathrm{cloud}}\,\Gamma - k,\; k\,|q_{\mathrm{eq}}| / q_0)$, which reproduces that sink at
$q = q_0$ and keeps the decay of the cloud within the relaxation rate $c_{\mathrm{cloud}}\,\Gamma$.
The rate vanishes where neither the precipitation nor the deposition shares the vapor
($k = c_{\mathrm{cloud}}\,\Gamma$). In the ice pass,
$\Delta q_{\mathrm{in}}$ is the cloud liquid that froze in the liquid pass. The fields `source` and
`rate` of the result are $s$ and $r$.

The thresholds of the `Kessler1M` and `NoSupersaturation` autoconversion laws make $r_a$ a
candidate: it applies where the solved content reaches the threshold. The fields `source_inactive`
and `rate_inactive` are $s$ and $r$ with $r_a = 0$. The two sources differ by
$(1 + \Delta t\,k)\,r_a\,(q_{\mathrm{thr}} - q)$, so the inactive source is the smaller one below
the threshold. A solve starts with every candidate active, switches the cells that end below their
threshold to the inactive source, and repeats. With a monotone transport matrix, each switch lowers
the solution, so a switched cell stays below its threshold and the iteration ends after at most as
many passes as there are cells. Other autoconversion laws enter with the rate of their donor at the
transported state and no threshold.

`realize_cloud_conversion` substitutes the solved $q$ into the balance of $\delta^+$ and returns the
increment of the precipitation of the same phase,
$\Delta t\,[r_a \max(0, q - q_{\mathrm{thr}}) + r_p\,q] + \Delta t\,c_{\mathrm{precip}}\,\delta^+$
with the accretion rate $r_p$, in which the exchange with the vapor is limited to the vapor present
(rain only evaporates) and the sum to the precipitation present, and the frozen cloud liquid
$\Delta t\,r_f\,q$ with the freezing rate $r_f$ ($r_o = r_p + r_f$). Liquid is solved first; its
increments update the state of the ice pass.

The latent heating limiter of the cell step does not see these sources. A host with a finite limit
restricts the split to the formation of cloud liquid and ice (`cloud_formation_only`) and passes
`without_cloud_formation` to the cell step, which then limits the other sources together.

---

## Average 2-moment warm rain tendencies

!!! warning "Experimental"
    The 2-moment average tendencies and the 2-moment cell step cover warm rain only. Their
    interface and numerics will change, without deprecation, when they are extended to the
    scheme with P3 ice.

`bulk_microphysics_tendencies(LinearizedAverage(), Microphysics2Moment(), mp, tps, ρ, T, q_tot,
q_lcl, n_lcl, q_rai, n_rai, Δt, nsub, constraint)` returns the average tendencies of the
2-moment warm rain scheme over $\Delta t$, with the fields of the instantaneous method; `nsub`
(1 by default) and `constraint` are optional. Each of the `nsub` substeps uses the solve of
the exponential substep above for the masses of cloud liquid and rain:

- The relaxation of cloud liquid toward saturation (timescale `condevap.τ_relax`, 10 s by
  default) and rain evaporation relax the vapor excess over liquid together, with the averaged
  excess of the joint relaxation. Cloud liquid approaches saturation monotonically for any
  $\Delta t$, to the linearization of the saturation in the temperature change of the step
  (below 1% of the excess for excesses up to 5% of the saturation content). The instantaneous
  tendency holds the rate $(q_v - q_{\mathrm{sat}})/(\tau\Gamma)$ over the step, which passes
  saturation for $\Delta t > \tau$ and oscillates with growing amplitude for
  $\Delta t > 2\tau$: added over 30 s, an excess of $10^{-3}$ g/kg in a cloud of 0.5 g/kg
  grows by more than a factor of 100 in twelve steps.
- Autoconversion and accretion decay the cloud liquid and feed the rain.
- The mass lost to the vapor is bounded as in the exponential substep, so rain that forms
  within the substep does not evaporate past saturation.
- Each number decays at the rate of its sinks and gains its sources; the rain drops from
  autoconversion and the drops lost to evaporation are scaled by the realized fraction of the
  mass of their process. The relaxation toward the limits of the mean particle mass is
  integrated over the substep, so a number ends between its value and the nearest number
  within the limits.

The latent heat of the condensation changes the saturation while the excess decays, and the
decay depends on what the host holds fixed while it adds the tendencies. `constraint` states it,
as for the cell step: `FixedDensityEnergy()` for a grid cell of a model with density and energy
as prognostic variables, `FixedPressureEnthalpy()` for a parcel or a subdomain at the pressure
of its environment. The excess decays at the rate $\Gamma/(\tau\,\Gamma_{\mathrm{rate}})$, with
the factor $\Gamma$ of the constraint and the factor $\Gamma_{\mathrm{rate}}$ of the rate of the
scheme, and the temperature changes between the substeps by `phase_change_ΔT`; at fixed
pressure, the density of a substep is that of the pressure at the start of the interval. A host
at fixed density and energy that adds the tendencies of `FixedDensityEnergy()` approaches
saturation monotonically for any $\Delta t$: a step of 30 s leaves 3% of an excess, and steps of
120 s to 600 s leave the curvature of the saturation (0.002% of an excess of $10^{-3}$ g/kg,
0.2% of an excess of 0.1 g/kg, at 285 K). At fixed pressure, the gas constant of the moist air
changes with the vapor content, which $\Gamma$ leaves out: a host at fixed pressure and enthalpy
that adds the tendencies of `FixedPressureEnthalpy()` keeps
$R_v\,q_{\mathrm{sat}}/(R_m\,\Gamma)$ of the excess after a long step, 0.6% at 285 K.

Without `constraint`, $\Gamma = \Gamma_{\mathrm{rate}}$: the latent heat $L_v(T)$, the moist
isobaric heat capacity, and $dq_{\mathrm{sat}}/dT$ at fixed density, with the temperature
changing by $L_v(T)/c_{pm}$ times the condensed mass between the substeps. A host at fixed
density and energy that adds these tendencies passes saturation in a step of 30 s or more,
by 14% of the excess at 30 s and by 20% at 120 s to 600 s (at 285 K and 1 kg/m³), because the
isochoric heat capacity warms the air more than $\Gamma_{\mathrm{rate}}$ assumes. The tendencies
of `FixedPressureEnthalpy()` differ from those without `constraint` by a median of 0.02% and at
most 6.5% of the largest mass tendency of a state, and those of `FixedDensityEnergy()` by a
median of 0.15% and at most 29% (3000 random warm states, `Δt` of 1 s to 1000 s, 1 to 3 substeps).

The average tendencies are those of the warm rain processes; the scheme with P3 ice has the
instantaneous method only.

---

## 2-moment cell step with sedimentation

!!! warning "Experimental"
    The 2-moment average tendencies and the 2-moment cell step cover warm rain only. Their
    interface and numerics will change, without deprecation, when they are extended to the
    scheme with P3 ice.

`coupled_step(Microphysics2Moment(), constraint, mp, tps, ρ, T, q_tot, x, S_in, D_sed, Δt, passes = 1)`
(or its alias `coupled_step_2m(constraint, ...)`) is the cell
step for the 2-moment warm rain scheme. `x` is a `WarmRain2M` with the masses and numbers of cloud liquid
and rain (`q_lcl`, `n_lcl`, `q_rai`, `n_rai`), and `S_in` and `D_sed` hold the sedimentation
inflow rate and decay rate of each of the four; the decay of a number is its fall speed over
the depth of the cell. `q_tot` is the vapor plus cloud liquid and rain: the step has no ice,
and a host with ice species passes its total water less their mass. The step returns the end
state `x_new`, the outflow `x_out`, the temperature change `ΔT` and the mean rates of the mass
processes, with

```math
x^{n+1} - x^n = S_{\mathrm{in}}\,\Delta t - x_{\mathrm{out}} + \Delta x_{\mathrm{mp}} ,
```
and the vapor changes by minus the sum of $\Delta x_{\mathrm{mp}}$ over the two masses.

- **Rates.** The process rates are evaluated at the means of the masses and numbers over the
  step under sedimentation alone, as in the 1-moment cell step. Rain that enters the cell
  during the step collects its cloud liquid and evaporates in the step in which it arrives.
- **Passes.** With `passes = 2`, the step is taken a second time from the same start, with the
  process rates evaluated at the means of the masses and numbers over the first pass. These
  means include the processes: where evaporation lowers the number of rain drops within the
  step, the second pass evaporates at the rate of the lower number. Each further pass uses the
  means of the pass before it. Two passes take twice the time of one.
- **Masses.** The masses follow the solve of the 1-moment cell step with the terms of the
  average 2-moment tendencies: the relaxation of cloud liquid and rain evaporation relax the
  vapor excess together with the factor $\Gamma$ of `constraint`, and autoconversion and
  accretion decay the cloud liquid and feed the rain. A sink to the vapor removes at most the
  pool $q^n + S_{\mathrm{in}}\,\Delta t$, and the condensate gains at most the vapor of the start of
  the step.
- **Numbers.** Each number follows $dn/dt = S - (D_{\mathrm{sed}} + \lambda)\,n$ with constant
  coefficients, so it stays non-negative. The decay $\lambda$ is the sum of the sinks relative
  to the number at which the rates are evaluated: autoconversion, self-collection and accretion
  for cloud droplets, self-collection for rain drops. The mass transfers of autoconversion and
  accretion are decays of the cloud liquid formed at the same state, so the droplet number and
  the cloud liquid decay together. Evaporation decays the rain number at
  $\lambda_{\mathrm{evap}} = \kappa\,D_{\mathrm{evap}}$, with $D_{\mathrm{evap}}$ the realized decay of
  the rain mass by evaporation (its mean rate over the mean rain mass of the step) and $\kappa$
  the ratio of the relative rates of number and mass of the scheme: the number follows the mass
  where saturation bounds the evaporation and where the rain evaporates entirely. The source
  $S$ is the inflow, and for rain drops also the breakup and the drops of the realized
  autoconversion. The relaxation toward the limits of the mean particle mass is integrated
  over the step with the masses at its end.
- **Activation.** A host adds its activation rate of cloud droplets [1/kg/s] to the inflow of
  `n_lcl`: an inflow of number is a constant source in the cell.

Without sedimentation, the masses, the temperature change and the droplet number are those of
the substep of the average tendencies with the same `constraint`. The rain number differs
where rain evaporates: the substep scales the number sink of its start by the realized
fraction of the evaporated mass, which leaves $e^{-\kappa}$ of the drops of rain that
evaporates entirely.

!!! details "Accuracy of the 2-moment cell step"

    Test cases (`test/microphysics_solvers/cell_step_2m_tests.jl`): 30 cells (a cloud that rain enters, a cloud with
    rain, clear air at 70% relative humidity with and without rain, an empty saturated cell, a
    cloud in air supersaturated by 2%, cloud and rain at 95%, a cloud and a cloud with rain at
    50%, and a thin cloud with rain at 80%, each without sedimentation and
    with the rain inflow and fall-out of a deep and of a shallow cell), intervals of 30 s, 60 s,
    300 s and 600 s in $n$ steps. The reference integrates the instantaneous tendencies of the
    scheme with the inflow and the decay of the sedimentation (classical Runge-Kutta method with
    steps of 0.05 s), which 1000 cell steps over 60 s approach to $7 \times 10^{-4}$. The error of
    the masses is the largest error of a mass or of its outflow relative to the largest mass
    change or outflow; that of the numbers is the larger of the errors of the two numbers, each
    relative to the change or outflow of its number. The table gives the median, mean and maximum
    over the 120 cases.

    | passes | $n$ |  | `FixedDensityEnergy` | `FixedPressureEnthalpy` |
    |:--- |:--- |:--- |:--- |:--- |
    | 1 | 1 | masses | 0.014, 0.090, 0.854 | 0.025, 0.093, 0.854 |
    | 1 | 4 | masses | 0.004, 0.035, 0.628 | 0.005, 0.036, 0.628 |
    | 2 | 1 | masses | 0.005, 0.032, 0.676 | 0.007, 0.036, 0.676 |
    | 2 | 4 | masses | 0.0006, 0.005, 0.219 | 0.0009, 0.006, 0.219 |
    | 1 | 1 | numbers | 0.058, 0.234, 1.91 | 0.056, 0.225, 1.79 |
    | 1 | 4 | numbers | 0.016, 0.055, 0.597 | 0.016, 0.054, 0.597 |
    | 2 | 1 | numbers | 0.015, 0.080, 1.57 | 0.015, 0.080, 1.58 |
    | 2 | 4 | numbers | 0.0015, 0.014, 0.254 | 0.0018, 0.014, 0.258 |

    The largest errors of the masses are those of a cloud without rain in steps of 600 s without
    sedimentation, in which autoconversion forms rain of $2 \times 10^{-6}$ kg/kg in the
    reference. With one pass, rain in clear air at 70% relative humidity without sedimentation
    has errors of up to 0.81. The evaporation of the scheme removes drops faster than mass
    ($\kappa > 1$): within 300 s, the number of drops falls by a factor of 20 and the evaporation
    rate with it, and one step, which holds the relative rate of its start, evaporates 1.8 times
    the mass that the reference evaporates. With the fall-out of a deep cell (a decay of
    $4 \times 10^{-3}$ 1/s), the error of the same state is 0.17. The largest errors of the numbers
    with one pass are relative to a change of 6% of the rain number in the reference, and with
    two passes relative to a change of 16% of the droplet number of the thin cloud, which
    evaporates within the step.

    One step with two passes has about the errors of four steps with one pass, in half their
    time, and four steps with two passes have a sixth of the mean errors of the masses of four
    steps with one pass. With `FixedDensityEnergy`, a third pass lowers the mean errors of one
    step to 0.019 for the masses and 0.060 for the numbers, and the largest error of the masses
    to 0.38.

    Steady rain shaft: rain in drops of $6.5 \times 10^{-8}$ kg falls through a cell at
    $D_{\mathrm{sed}} = 1/15$ 1/s (its number at 3/4 of that) in air at 50% relative humidity and
    283 K, with the inflows that keep mass and number steady under the fall-out and the evaporation
    rates of the scheme, $E$ for the mass. As in the 1-moment cell step, the joint relaxation
    evaporates $E\,\Delta t\,\varphi_1(-x)$ where the rates are those of the steady state, with $x$
    the ratio of $E\,\Delta t$ to the mass that saturates the cell. In steps of 1 s to 600 s, a
    cell with 0.03 g/kg of rain ($x \le 0.04$) evaporates 0.5% to 14% more, and a cell with 1 g/kg
    of rain ($x = 2.2$ at 600 s) 1% to 20% more. The excess is that of the rates at the means of
    the masses and numbers under sedimentation alone: the numbers evaporate 3 to 5 times as fast
    as the mass, relative to their content, so their means under sedimentation alone exceed the
    steady numbers by up to 36%, and the evaporation rate of the scheme grows with the number.
    With two passes, the cell with 0.03 g/kg of rain evaporates up to 0.9% less, and the cell with
    1 g/kg of rain up to 7.4% more.

    In a column of subsaturated air that rain falls through (cells of 200 m, relative humidities
    of 30% and 60%, the fall speeds of the scheme), the mean drop mass exceeds its upper limit in
    the integration of the instantaneous tendencies as well: evaporation removes drops faster than
    mass, the mass falls faster than the number, and the relaxation of the number toward the
    limits has a timescale of 100 s, several times the fall time through a cell. With steps of 1 s,
    the mean drop mass reaches 3.4 times the upper limit; with steps of 30 s, 2.5 times; with steps
    of 120 s, 1.4 times; and with steps of 600 s, it stays within the limits, because the
    relaxation is integrated over the step. The mean drop mass stays above its lower limit.

---

## Sparse 4×4 structure

The matrix $A = I/\Delta t - M$ of the implicit solve has a fixed sparse structure,

```math
A =
\left[
\begin{array}{cc|cc}
A_{\mathrm{lcl},\mathrm{lcl}} & A_{\mathrm{lcl},\mathrm{icl}} & 0 & 0 \\
A_{\mathrm{icl},\mathrm{lcl}} & A_{\mathrm{icl},\mathrm{icl}} & 0 & 0 \\
\hline
A_{\mathrm{rai},\mathrm{lcl}} & A_{\mathrm{rai},\mathrm{icl}} & A_{\mathrm{rai},\mathrm{rai}} & A_{\mathrm{rai},\mathrm{sno}} \\
A_{\mathrm{sno},\mathrm{lcl}} & A_{\mathrm{sno},\mathrm{icl}} & A_{\mathrm{sno},\mathrm{rai}} & A_{\mathrm{sno},\mathrm{sno}}
\end{array}
\right].
```

Melting and freezing couple the two cloud species, and the two precipitation species.
Autoconversion and accretion move mass from the cloud to the precipitation species.
No process transfers mass from a precipitation species to a cloud species, so the upper right block is zero.
This allows an efficient solve:

-  $q_{\mathrm{lcl}}$ and $q_{\mathrm{icl}}$ are solved as a coupled **2×2 system**
-  $q_{\mathrm{rai}}$ and $q_{\mathrm{sno}}$ are then solved as a **2×2 system**, with the new cloud species as sources

This avoids forming or inverting a full dense matrix and is efficient on both CPU and GPU.

---

## Substepping

A single linearization assumes the operator $M$ is constant over the model time step.
Substeps rebuild $M$ and $e$ from the updated state, which captures nonlinear effects and regime changes, for example near freezing.
As `nsub` increases, the solution approaches the nonlinear evolution of the system.

---

## Thermodynamic assumption

Within each timestep, we assume that **thermodynamic variables such as density and energy remain approximately constant**. As a result, temperature changes are modeled solely through latent heating:

```math
\frac{dT}{dt}
=
\frac{L_v}{c_p} \left(\dot{q}_{\mathrm{lcl}} + \dot{q}_{\mathrm{rai}}\right)
+
\frac{L_s}{c_p} \left(\dot{q}_{\mathrm{icl}} + \dot{q}_{\mathrm{sno}}\right)
```

Here ``L_v`` and ``L_s`` are the constant reference latent heats
  (at the thermodynamic reference temperature) and ``c_p`` is the
  dry-air specific heat capacity.
This applies to the 1-moment `LinearizedAverage` substep; `coupled_step` (`coupled_step_1m`, `coupled_step_2m`), and 2-moment `LinearizedAverage` with a `ThermodynamicConstraint` use the constraint-dependent heat capacity and latent heats of `PhaseChangeHeating`.

---

## Processes in the code

`_microphysics_source_terms` returns each 1-moment process as a term of its kind:

| Kind                    | Constructor                              | Example |
| ----------------------- | ---------------------------------------- | ------- |
| Transfer                | `Transfer(:Donor => :Receiver, S)`       | `Transfer(:q_lcl => :q_rai, S)`, autoconversion |
| Exchange with the vapor | `VaporExchange(:Condensate, S)`          | `VaporExchange(:q_sno, S)`, deposition on snow  |
| Relaxation              | `VaporRelaxation(:Condensate, S, τ)`     | `VaporRelaxation(:q_lcl, S, τ)`, condensation   |
| Joint relaxation        | `JointVaporTransfer(:Condensate, Δq, D)` | the transfer solved by the joint relaxation, and the decay of a sink at its rate |

To add a process to the 1-moment scheme, compute its rate in `Microphysics1M` and add its term to `_microphysics_source_terms`.
The instantaneous tendencies, the entries of $M$ and $e$, the rate of the process in the verbose modes and its treatment by the latent-heating limiter follow from the term: a transfer between a liquid and an ice species (`:q_lcl`, `:q_rai` versus `:q_icl`, `:q_sno`) and every exchange with the vapor change phase.
A transfer from a precipitation species to a cloud species is not supported, because the block solve assumes that the upper right block of $M$ is zero.

---

## Example figures

```@example
include("plots/BulkTendencies_plots.jl")
```

![](bulk_microphysics_linearized_convergence.svg)

The figure compares:

- a **nonlinear reference solution**, obtained using a finely substepped explicit integration
- the **linearized implicit method** with different numbers of substeps (`nsub`)
- a **single explicit update** using the instantaneous tendency at $t=0$
- **explicit updates**, using the instantaneous tendency with $10$ substeps

### Initial conditions

-  $\rho = 1\,\mathrm{kg/m^3}$
-  $q_{\mathrm{tot}} = 13\,\mathrm{g/kg}$
-  $q_{\mathrm{lcl}} = q_{\mathrm{rai}} = 1\,\mathrm{g/kg}$
-  $q_{\mathrm{icl}} = q_{\mathrm{sno}} = 0.5\,\mathrm{g/kg}$
-  $T = 278.15\,\mathrm{K}$

These conditions activate multiple processes simultaneously (liquid, ice, rain, and snow interactions) and are close to freezing, making the case strongly nonlinear.

### Interpretation

- `nsub = 1` corresponds to a **single linearization over the full step**, which is the least accurate but cheapest approximation.
- Increasing `nsub` improves the solution by updating the linearization more frequently.
- For sufficiently large `nsub`, the solution approaches the nonlinear reference trajectory. Even `nsub = 2` agrees well with the nonlinear solution.
- The dashed line (instantaneous tendency) shows a simple explicit Euler step, which can significantly deviate from the true evolution.
- The yellow dash-dotted line shows an integration using instantaneous tendencies with 10 substeps and exhibits significant instabilities. Thus, without the linearized model, even 10 substeps do not converge.

This demonstrates that the linearized implicit substepping method provides a controllable trade-off between **cost and accuracy**, while maintaining stability.

---

## Current limitations

- `LinearizedAverage` tendencies and coupled cell steps are implemented for the 1-moment scheme and for the 2-moment warm rain scheme. The 2-moment ones are experimental.
- `LinearizedAverageVerbose` is implemented for the 1-moment scheme.
- For the 0-moment scheme and for 2-moment warm rain + P3 ice, only instantaneous bulk tendencies are available.
