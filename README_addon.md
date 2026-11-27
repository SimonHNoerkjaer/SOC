# SOC addon: luminosity-weighted point-source packets

Implemented by Simon Hilding-Nørkjær, 26 November 2026.
Documentation prepared 27 November 2026.

This addon describes the point-source changes in `ASOC.py`,
`ASOC_aux.py`, and `kernel_ASOC.c`.

## Purpose

The original point-source calculation assigns the same number of
photon packets to every star. Sources with very different luminosities
therefore receive equal sampling effort.

The new mode distributes a fixed total packet budget according to
each source's monochromatic luminosity. Bright sources receive more
packets, while every source emitting at that frequency receives a
minimum allocation.

Individual packet weights preserve each source's luminosity.
The change concerns sampling effort, rather than the physical
radiation emitted by the sources.

## Configuration

Use the new keyword:

```ini
psbudget 1073741824    # 1024 Mi packets total per frequency
```

`psbudget` is the total across all point sources at each simulated
frequency. It is not a per-source count and not a budget shared
between frequencies.

The allocation is recalculated at every frequency using the loaded
source spectra, including each `pointsource` scaling factor.

Only one of these settings may be positive:

| Setting | Meaning |
|---|---|
| `pspackets` | Original equal packet count per source, adjusted by the existing launch calculation. |
| `psbudget` | Total packet budget across sources, distributed by monochromatic luminosity. |

When using `psbudget`, remove or comment out `pspackets`.

This implementation applies to the radiation-field calculation in
`ASOC.py`. Separate scattering programs have not been adapted.

## Budget rounding and minimum allocation

Let:

- \(B\) be the requested `psbudget`;
- \(G\) be the number of OpenCL work items, `GLOBAL`;
- \(M\) be the number of source-table entries.

The code calculates

\[
M = \left\lfloor \frac{B}{G} \right\rfloor,
\qquad
B_{\mathrm{actual}} = GM.
\]

The actual budget is therefore rounded down to a multiple of `GLOBAL`.

With the current default \(G=32768\), each source receives packets
in multiples of 32,768. This number is the work-item count, not the
number of physical GPU cores.

Every emitting source receives at least one table entry. Consequently,
a feasible budget must satisfy

\[
B_{\mathrm{actual}} \geq G S_\nu,
\]

where \(S_\nu\) is the number of sources with positive luminosity at
frequency \(\nu\).

Examples with \(G=32768\):

| Emitting sources | Minimum total packets |
|---:|---:|
| 24 | 786,432 |
| 10,545 | 345,538,560 |

The floor follows the actual `GLOBAL` value. If the work-item count
changes, the packet allocation quantum changes with it.

## Allocation at each frequency

For source \(i\), the loaded and scaled monochromatic luminosity is
\(L_{\nu,i}\).

Sources with \(L_{\nu,i}=0\) receive no table entries. For the remaining
sources:

1. Reserve one entry per emitting source.
2. Distribute the remaining \(M-S_\nu\) entries proportionally to
   \(L_{\nu,i}\).
3. Round those additional allocations downward.
4. Assign leftover entries to the largest fractional remainders.

Before rounding, the additional allocation is

\[
x_i =
(M-S_\nu)
\frac{L_{\nu,i}}{\sum_j L_{\nu,j}}.
\]

The resulting integer repetition counts \(k_i\) satisfy

\[
k_i \geq 1
\quad\text{for emitting sources},\qquad
\sum_i k_i=M.
\]

Ties in fractional remainders follow source order through a stable sort.

The table contains source \(i\) exactly \(k_i\) times and is then
shuffled reproducibly.

If all sources have zero luminosity at a frequency, the stellar
calculation for that frequency is skipped. An insufficient budget
raises an explicit error.

## Existing worker loop and exact packet counts

The implementation retains SOC's existing launches and packet loop.
Every worker traverses the complete source table once, starting at
a worker-dependent offset:

```c
level0 = (int)PS[NO_PS + ((III+id)%BATCH)];
```

Here, `BATCH` equals the table length \(M\).

Because each of the \(G\) workers visits every table entry, source
\(i\) emits exactly

\[
N_{\nu,i}=Gk_i
\]

packets.

A star with one entry receives one packet from every worker:
\(G\) packets in total. Workers are not dedicated to individual stars.

The counts are exact rather than random draws from a source-selection
probability distribution.

## Photon normalization

Each source's initial packet weight uses its actual assigned count:

\[
P_{\nu,i}
=
\frac{L_{\nu,i}}
{h\nu\,N_{\nu,i}\,\ell_{\mathrm{root}}^2},
\]

where:

- \(h\) is Planck's constant;
- \(\nu\) is the current frequency;
- \(\ell_{\mathrm{root}}=\texttt{USER.GL}\times\texttt{PARSEC}\)
  is the root-cell width in centimetres.

The normalization obeys

\[
N_{\nu,i}P_{\nu,i}
=
\frac{L_{\nu,i}}
{h\nu\,\ell_{\mathrm{root}}^2}.
\]

Thus, assigning more packets reduces their individual weights while
preserving the represented source luminosity.

Allocation and normalization arithmetic use float64, with integer
counts stored as int64. The uploaded packet weights remain float32,
matching the existing kernel.

Existing frequency integration and external-source angular corrections
continue to operate on these packet weights.

## Buffer layout and reproducibility

The existing `PS_buf` is enlarged in weighted mode:

```text
[NO_PS photon weights][BATCH source indices]
```

Both parts are uploaded together as a contiguous float32 array at each
frequency. Source indices within the configured source limit are
exactly representable as float32 integers.

The kernel argument list is unchanged.

A separate NumPy `RandomState` shuffles the source table. Its seed is
derived from `USER.SEED` and the frequency index:

```python
PS_SEED = (int(abs(USER.SEED) * 2147483647) + IFREQ) % 4294967296
```

This does not consume the random stream used by SOC's photon transport.
The transport RNG initialization is unchanged, although changing source
allocations changes which trajectories use its random numbers.

The `PS_WEIGHTED` compiler definition selects the new source lookup.
Without a positive `psbudget`, the original equal-source selection
remains active.

## Source capacity

`MAXPS` has been increased from 4000 to 16384.

The existing position and scaling arrays use this larger capacity.
The actual source count remains `USER.NO_PS`; increasing the capacity
does not create additional sources or packets.

## Source-spectrum input formats

The luminosity reader now supports both formats below.

### Original binary format

A file containing exactly `NFREQ` raw float32 luminosities:

```text
Lnu[0], Lnu[1], ..., Lnu[NFREQ-1]
```

There is no header or frequency column. Values must follow the optical
frequency grid in the same order.

### ASCII format

A table with `NFREQ` rows and two columns:

```text
# frequency_hz Lnu_erg_s_Hz
9.99310000000000000e+10 4.62100747081702500e+14
...
```

Column 1 contains frequency in Hz. Column 2 contains luminosity in
erg/s/Hz. Commented headers beginning with `#` are supported.

The frequency column must match the optical grid, using relative
tolerance \(10^{-6}\) and zero absolute tolerance.

The reader identifies the binary format by its exact size,
`4 * NFREQ` bytes. Otherwise, it attempts to read an ASCII table.

It checks source scaling and luminosities for finite, nonnegative
values and rejects scaled values exceeding the float32 range.
The optional `pointsource` scaling factor is applied once.

The filename extension does not determine the format.

## Integer limits and example budgets

The existing kernel interface uses signed 32-bit packet arguments.
The new parser therefore accepts

\[
0 \leq \texttt{psbudget} \leq 2147483647.
\]

Zero disables the new mode. Exactly \(2^{31}=2147483648\) is not accepted.

For \(G=32768\), the largest usable actual total is 2,147,450,880.
The convenient 2047 Mi setting is slightly below that maximum.

Here, \(1\,\mathrm{Mi}=2^{20}\) packets.

| Budget | `psbudget` value |
|---|---:|
| 2047 Mi | 2146435072 |
| 1024 Mi | 1073741824 |
| 512 Mi | 536870912 |
| 256 Mi | 268435456 |
| 128 Mi | 134217728 |
| 64 Mi | 67108864 |
| 32 Mi | 33554432 |
| 16 Mi | 16777216 |
| 8 Mi | 8388608 |
| 4 Mi | 4194304 |

Each setting must still satisfy the minimum allocation for the number
of emitting sources.

For comparisons with old runs, compare actual total packet counts:
an old `pspackets` value applies separately to every source.

For example, 24 sources with `pspackets 4194304` produce 100,663,296
packets per frequency. The corresponding total-budget setting is
`psbudget 100663296`.

Constant stellar radiation is calculated separately from the subsequent
dust-emission iterations. Additional temperature iterations do not
independently resample the stellar field.

## Implementation map

| File | Changes |
|---|---|
| `ASOC_aux.py` | Source capacity, `psbudget` parsing and validation, ASCII/binary spectrum reader. |
| `ASOC.py` | Budget rounding, buffer allocation, compiler flag, monochromatic allocation, normalization, table shuffle and upload. |
| `kernel_ASOC.c` | Conditional table-based source lookup inside the existing point-source emission branch. |
| `README.md` | Keyword and spectrum-format documentation. |

## Verification status

Checks completed during implementation:

- Python syntax checks.
- OpenCL syntax checks of the source-selection addition in both modes.
- Preprocessing of the complete kernel in both modes.
- Lightweight in-memory allocation, normalization, and repeatability checks.
- Reading the 24-source ASCII example and the original binary layout.
- Checks of zero emission, insufficient budgets, and legacy normalization.

These checks establish syntax and basic allocation consistency.
They do not establish production runtime, convergence improvement,
or performance on LUMI-G.
