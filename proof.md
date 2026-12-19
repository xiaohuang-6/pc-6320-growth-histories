# Sharp radius-width and tail-count bounds from unpaired condensation histories

Suppose a parcel calculation retains the initial sizes of continuing droplets and a collection of growth histories, but the pairing between the two is unknown or uncertain. Can changing only this dependence reverse a spectral broadening claim? The answer can be bounded exactly while respecting complete evaporation at intermediate times. The same calculation gives sharp bounds on a tail count at any specified radius.

## Inputs and scope

Consider a local sample of equal-number droplets at a fixed time and height. For a continuing droplet use the diffusional approximation
$$
R^2(t)=a_i+D_j(t),\qquad a_i=R_i^2(0),\qquad
D_j(t)=2\int_0^t G_j(s)S_j(s)\,ds .
$$
Here $S_j$ is the supersaturation and $G_j$ the condensational coefficient along trajectory $j$. This is the large-droplet reduction of the growth law in [Sardina et al. (2018), Eq. (11)](https://research.chalmers.se/publication/500972/file/500972_Fulltext.pdf), with curvature and solute effects dropped. For the physical context of droplet size correlations and mixing see [D'Alessandro, Wood and Blossey (2026)](https://acp.copernicus.org/articles/26/4067/2026/). Near activation the simple radius-squared law can be inaccurate.

For each of $n$ complete, continuous histories retain two numbers together,
$$
b_j=-\min_{0\le t\le T}D_j(t),\qquad d_j=D_j(T).
$$
A droplet must stay strictly above zero to continue, so pairing $i,j$ is permissible exactly when $a_i>b_j$. A positive physical cutoff $R_c$ can instead be enforced by adding $R_c^2$ to $b_j$. For discrete histories use the minimum over sampled times with piecewise-linear interpolation. Use the initial-size multiset of **continuing** droplets. Hold fixed the terminal radii $z_k$ of any additional activations or reactivations. Missing droplets are excluded. An empty terminal sample has undefined width.

These are conditional bounds. Histories, survivor membership and the additional cohort are fixed inputs. In a coupled cloud, changing droplet trajectories can change vapour depletion, activation or survival itself. Those effects require new inputs.

## Two assignments bound all convex moments

Process $a_i$ in increasing order. Maintain the unused histories with $b_j<a_i$. If this set ever becomes empty the inputs are infeasible. Otherwise choose one history from that set and remove it.

* Choosing the **largest** $d_j$ each time minimizes the terminal radius variance.
* Choosing the **smallest** $d_j$ each time maximizes the terminal radius variance.

The resulting squared radii minimize and maximize, respectively, the sum of **every** convex function of squared radius. In particular they also bound all squared-radius excesses $\sum (R^2-q)_+$ simultaneously. Sorting by the barrier and using an ordered multiset takes $O(n\log n)$ time.

**Proof.** Any history available at the current size $a$ remains feasible at any later size $a'\ge a$. Hence an available desired history can always be exchanged into the current slot in a feasible completion. This also proves the feasibility test by induction. For $d\le d'$ and convex $\phi$,
$$
\phi(a+d)+\phi(a'+d')\ge \phi(a+d')+\phi(a'+d).
$$
This follows by monotonicity of the increment over an interval of length $d'-d$. The exchange that puts the smaller increment first can therefore only increase the convex sum. The opposite exchange can only decrease it. Induction proves both assertions for squared radii. For radii, write $N=n+\#\{z_k\}$ and
$$
V=\frac{\sum_i a_i+\sum_j d_j+\sum_k z_k^2}{N}
-\left(\frac{\sum_i\sqrt{a_i+d_{\pi(i)}}+\sum_k z_k}{N}\right)^2 .
$$
The first term is fixed, and the radius sum is nonnegative. Apply the convex result to $\phi(x)=-\sqrt{x}$. This proves the variance rule including the additional cohort. Both extremes are attained.

## Pointwise shape bounds

For a threshold $r\ge0$, count droplets with $R\le r$. At size $a$ let $q=r^2-a$. Use the same availability test.

* To maximize the count choose the largest available $d\le q$. If none exists take the largest available $d$.
* To minimize the count choose the smallest available $d>q$. If none exists take the smallest available $d$.

Add the fixed count of $z_k\le r$ and divide by $N$ for bounds on the empirical cumulative distribution. The optimizing assignments may differ with $r$.

**Proof.** Later cutoffs $q'$ are no larger than $q$. For maximization, if an alternative matched another success now, moving that smaller successful increment to the later slot preserves any later success. If the alternative failed now, gaining a success compensates for any loss later. When no success is possible now, all currently available increments also fail later. For minimization maximize failures. If another increment failed now it too will fail later, so exchanging it with the chosen failure costs nothing. If a success was used now, the new failure compensates for any later loss of a failure. If all choices succeed now, putting the smallest first leaves a larger one later, which cannot reduce the failure count. Induction proves sharpness. An ordered multiset again gives $O(n\log n)$ time per threshold.

## Interpreting mixing comparisons

Against a known undiluted width $\sigma_0$, broadening is guaranteed for the stated inputs exactly when the minimum width exceeds $\sigma_0$. Narrowing is guaranteed when the maximum lies below it. If the extremes strictly straddle $\sigma_0$, both signs occur for admissible pairings. The same test uses disjoint intervals when both samples have unknown pairings and their choices are independent.

For a reproducible illustration, the accompanying C++ program advances 8,192 synthetic droplets for 600 steps. Initial radii are concentrated near 8. A shared dry-air event occurs with probability $0.03 e$ per step. In the heterogeneous runs each droplet sees five times the dry impulse with probability 0.2 on those steps. Different droplets have independent Gaussian supersaturation innovations. The toy rules for loss and reactivation are explicit in the code. They serve only to generate input samples. The table reports single realizations in model radius units.

| $e$ | continuing | reactivated | minimum SD | actual SD | maximum SD | possible count at or below 10 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 8192 | 0 | 0.656 | 0.929 | 1.138 | 0 to 46 |
| 0.3 | 7212 | 537 | 2.511 | 2.680 | 2.858 | 795 to 1597 |
| 0.6 | 2227 | 1566 | 3.471 | 3.608 | 3.807 | 2514 to 2948 |
| 0.9 | 979 | 3264 | 2.826 | 2.880 | 2.948 | 3628 to 3852 |

In these samples the increase from $e=0$ to $0.3$ and the decrease from $0.6$ to $0.9$ both survive every permitted re-pairing. At $0.9$ most active droplets have reactivated. Treating those droplets as continuously growing from their cloud-base radii would change the question. No meteorological entrainment threshold is inferred from these synthetic event probabilities.

## Verification

Run the standalone standard-library Python script verify.py to compare both rules with exhaustive enumeration over small samples. It checks 120 populations, 14,031 feasible permutations and seven thresholds per population. Compile demo.cpp with a C++17 compiler and run the executable to reproduce the larger illustration. demo.txt records the reference output from GNU libstdc++. Normal variates can differ across standard library implementations. Cases 0 through 3 use common forcing and cases 4 through 7 give the heterogeneous runs in the table.
