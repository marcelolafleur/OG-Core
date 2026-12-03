# Private investment from several industries: theory note

Status: design note for OG-Core issue #975 (part 2 of the work on PR #1192).
Written before the code. Notation follows the OG-Core documentation
(`firms.md`, `market_clearing.md`, `stationarization.md`); all variables
are stationarized and hats are dropped.

## 1. What changes, and what does not

Today industry $M$ is the only supplier of private capital goods. Capital is
then measured in units of good $M$, the numeraire, so its price is one, the
firm's first-order condition for capital carries no price of capital, and
capital-market clearing can be written in physical units
($K_t = K^d_t + K^f_t$ with $K^d_t = B_t - D^d_t$). This is "Fix A" in
`composite_price_followup.tex`: consistent because one industry makes all
capital.

Part 2 lets several industries supply private investment through row
$I+2$ of the input-output matrix (row index $I+3$ in one-based notation,
after the government consumption and infrastructure rows). It keeps
**one homogeneous capital good** that firms in every industry rent. One
unit of new capital is a fixed-coefficient (Leontief) bundle of
$\pi^K_m$ units of the output of each industry $m$, with
$\sum_m \pi^K_m = 1$. This is the Ballard, Fullerton, Shoven and Whalley
(1985, ch. 4) treatment the issue refers to: a capital-goods matrix that
maps industry outputs into the investment good, as the consumption matrix
maps them into consumption goods.

It is not the heterogeneous-capital model of Evans's note
(`og_price_functions.tex`), where each industry has its own capital good
with its own price and depreciation rate. With one capital good there is
one price of capital, one depreciation rate, and capital moves freely
between industries, so the household side, the arbitrage that equalizes
the return across industries, and the solution method keep their form.
What must change is that capital now has a price $p_{K,t} \neq 1$: the
capital first-order condition and capital-market clearing must carry it
(the point of Appendix A-5 and of `composite_price_followup.tex`,
Problem 1), or the left-out Walras equation fails.

## 2. Price of capital

$$
p_{K,t} = \sum_{m=1}^{M} \pi^K_m\, p_{m,t}, \qquad p_{M,t} = 1 .
$$

If $\pi^K = e_M$ (all investment from industry $M$), $p_{K,t} \equiv 1$.

## 3. Timing and the user cost of capital

Capital used in period $t$, $K_t$, is bought at the end of period $t-1$ at
price $p_{K,t-1}$. In period $t$ the owner receives the after-tax rental,
the tax shields, and keeps the undepreciated capital, now worth
$(1-\delta)p_{K,t}$. Arbitrage with the return $r_t$ on other assets gives
the user cost per unit of capital (Hall and Jorgenson 1967, as in Evans's
profit function):

$$
u_t \equiv (1 + r_t)\,p_{K,t-1} - (1-\delta)\,p_{K,t}
          - \tau^b_{m,t}\delta^\tau_{m,t}\, p_{K,t-1}
          - \tau^{inv}_{m,t}\,\delta\, p_{K,t-1} .
$$

Design choice (tax base): tax depreciation and the investment tax credit
are taken on the value of capital at its purchase price $p_{K,t-1}$
(historical cost). In the steady state the choice does not matter.

The firm's capital condition in every industry is

$$
(1-\tau^b_{m,t})\, p_{m,t}\, MPK_{m,t} = u_{m,t}
\quad\Longleftrightarrow\quad
r_t = \frac{(1-\tau^b_{m,t})p_{m,t}MPK_{m,t} + (1-\delta)p_{K,t}
      + (\tau^b_{m,t}\delta^\tau_{m,t} + \tau^{inv}_{m,t}\delta)p_{K,t-1}}
      {p_{K,t-1}} - 1 .
$$

The ratio $p_{K,t}/p_{K,t-1}$ is the capital gain. In the steady state
$p_{K,t} = p_{K,t-1} = \bar{p}_K$ and

$$
(1-\tau^b_m)\, \bar{p}_m\, \overline{MPK}_m
  = \bar{p}_K\left(\bar{r} + \delta - \tau^b_m\delta^\tau_m
                   - \tau^{inv}_m\delta\right).
$$

**Reduction.** With $p_{K,t} \equiv 1$:
$u_{m,t} = r_t + \delta - \tau^b\delta^\tau - \tau^{inv}\delta$, which is
$(1-\tau^b)$ times OG-Core's cost of capital (`firm.get_cost_of_capital`),
and the condition is `firm.get_r`.

Every other firm condition in OG-Core (capital-output and capital-labor
ratios, the wage implied by a given return, capital demand at the world
interest rate) goes through the cost of capital, so they all carry
$u_{m,t}/(1-\tau^b_{m,t})$ in place of the present cost of capital. The
labor condition and the industry price condition
($p_{m,t} = w_t / MPL_{m,t}$, `firm.get_pm`) are unchanged.

## 4. Households, wealth and capital-market clearing

Household savings $b_{j,s,t}$, aggregate wealth $B_t$, bequests, pensions
and the funded pension fund's assets $F_t + Z_t$ are values in units of the
numeraire. Households earn the portfolio return $r_{p,t}$ on them, as now.
Capital-market clearing is in value:

$$
p_{K,t-1}K^d_t = B_t + F_t + Z_t - D^d_t,
\qquad
K_t = K^d_t + K^f_t ,
$$

where $K^d_t$, $K^f_t$ and $K_t$ are physical units of the capital good.
Foreign capital follows OG-Core's rule in physical units:
$K^f_t = \zeta_{K,t}\,(K^{open}_t - K^d_t)$, with $K^{open}_t$ the capital
demand at the world interest rate (computed with the user cost at
$r^*_t$ and the same prices of capital).

**Portfolio return.** `aggregates.get_r_p` weights the return on capital
and on government debt by their values, and adds the public-capital rent
per unit of private capital. With priced capital both must use the value
$p_{K,t-1}K_t$:

$$
r_{K,t} = r_t + \frac{\sum_m (1-\tau^b_{m,t})p_{m,t}MPK_{g,m,t}K_{g,t}}
                     {p_{K,t-1}K_t},
\qquad
r_{p,t} = \frac{r_{gov,t}D_t + r_{K,t}\,p_{K,t-1}K_t}{D_t + p_{K,t-1}K_t}.
$$

## 5. Investment and goods markets

Physical investment by domestic owners (as `aggregates.get_I`, including
immigrants' wealth) and by foreign owners:

$$
I^d_t = e^{g_y}(1+\tilde g_{n,t+1})K^d_{t+1} - (1-\delta)K^d_t
        \;(-\text{immigrant term}),
\qquad
I^f_t = e^{g_y}(1+\tilde g_{n,t+1})K^f_{t+1} - (1-\delta)K^f_t .
$$

Both are made of the composite capital good, so industry $m$ supplies
$\pi^K_m(I^d_t + I^f_t)$.

Foreign sector. OG-Core's net capital outflows,
$(r_t+\delta)K^f_t - \Delta D^f + r D^f$, contain the foreign-financed
investment: in physical units the payment to foreign capital owners less
the new foreign investment is
$NX^K_t = (1+r_t)K^f_t - e^{g_y}(1+\tilde g_{n,t+1})K^f_{t+1}$, and
$NX^K_t + I^f_t = (r_t+\delta)K^f_t$. Industry $M$ supplies all of it today.
With priced capital, the value paid to foreign capital owners less their
new investment is

$$
NX^K_t = (1+r_t)p_{K,t-1}K^f_t - p_{K,t}\,e^{g_y}(1+\tilde g_{n,t+1})K^f_{t+1},
\qquad
NX^K_t + p_{K,t}I^f_t = \bigl[(1+r_t)p_{K,t-1} - (1-\delta)p_{K,t}\bigr]K^f_t .
$$

The net export flow $NX^K_t$ (with the debt, remittance and aid flows)
stays in units of the numeraire, on industry $M$; the investment $I^f_t$ is
goods from all industries. Goods-market clearing:

$$
Y_{m,t} = C_{m,t} + \pi^g_m G_t + \pi^{I_g}_m I_{g,t}
          + \pi^K_m (I^d_t + I^f_t)
          + \mathbb{1}[m=M]\bigl(NX^K_t - \Delta D^f_t + r_{p,t}D^f_t
          - RM_t - FA_t\bigr).
$$

**Walras.** Summing $p_{m,t}\times$ these conditions, the value of output
equals factor and tax income ($wL$, the after-tax rental $u_t K_t$ net of
tax shields, public-capital rent, business taxes). The household and
government budget constraints and $p_{K,t-1}K^d_t = B_t + F_t + Z_t - D^d_t$
then imply that industry $M$'s condition holds when the other $M-1$ hold,
because the household's return on the value $p_{K,t-1}K^d_t$ is exactly
$u_t K^d_t + (1-\delta)p_{K,t}K^d_t - p_{K,t-1}K^d_t$ plus tax shields,
and their next-period purchase $p_{K,t}K^d_{t+1}$ is
$p_{K,t}[I^d_t + (1-\delta)K^d_t]$ (growth adjusted). Without the price
in the capital condition or in capital-market clearing these terms do not
cancel, and industry $M$'s market does not clear: the left-out Walras
equation of `composite_price_followup.tex`. This is the residual to check
numerically (`resource_constraint_error`).

## 6. Solution method

The unknowns do not change except for one: industry prices $p_m$ are
already outer-loop unknowns, and $p_K$ is a fixed combination of them. As
with industry output and government consumption in part 1, industries
$m<M$ produce what is demanded of them, and industry $M$ takes the labor
and capital left over. The demand for investment goods from industries
$m<M$ needs $I^d_t$ and $I^f_t$ before industry output is known:

* $I^d_t$ is known before the industry loop: $K^d_t = (B_t + F_t + Z_t -
  D^d_t)/p_{K,t-1}$ from the households' savings.
* $I^f_t$ depends on $K^f_t$, which depends on capital demand at the world
  rate, which depends on industry output. This circularity is closed with
  a guess of foreign-owned capital $K^f$, carried as an outer-loop
  variable (an extra steady-state unknown, and a path accelerated with
  the prices on the transition, as government consumption in part 1),
  used only when industries other than $M$ supply investment and
  $\zeta_K > 0$.

The transition path adds the capital gain: the user cost in period $t$
uses $p_{K,t-1}$ and $p_{K,t}$ from the current guess of the price paths.
Period 0 needs $p_{K,-1}$. Design choice: $p_{K,-1} = p_{K,0}$, so existing
capital is valued at period-0 prices and households get no revaluation
gain or loss in period 0. (The alternative, the baseline steady-state
price, gives a windfall on the initial stock when a reform moves prices
at $t=0$.)

## 7. Reduction to today's model

If row $I+2$ is $e_M$: $p_{K,t} \equiv 1$, the user cost is OG-Core's cost
of capital, $K^d_t = B_t + F_t + Z_t - D^d_t$, $r_{p,t}$ is today's, the
investment demand is all on industry $M$, $NX^K_t + p_K I^f_t =
(r_t+\delta)K^f_t$ is today's outflow term, and no new unknown is added.
In the code the new terms are used only when row $I+2$ puts weight on an
industry other than $M$, so that case runs master's code path and gives
bit-identical results.

## 8. What to test

1. Row $I+2 = e_M$ (or absent) reproduces master exactly (SS and TPI).
2. With investment from several industries: every industry's goods market
   clears, including industry $M$ (Walras), in SS and on the transition.
3. Value clearing: $p_K K^d = B + F + Z - D^d$; the firm condition holds
   with $p_K$; $r_p$ uses values.
4. Ethiopia's rows (government, infrastructure and investment from the
   SAM) solve SS and TPI with Anderson acceleration and $\nu \le 0.2$;
   report iterations and residuals, and the industry value-added shares
   against the data.
