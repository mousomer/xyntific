# Video Compression Technical Report

Omer Moussaffi · 20 November 2010 · Research draft

[Read the original report (PDF, 54 pages)](reportOmer.pdf)

The report explores wavelet transforms for arbitrary image dimensions, the organisation of coefficients into non-dyadic zerotrees, directional transforms across video frames and wavelet filter optimisation. The PDF preserves the original draft. The notes below distinguish the 2010 proposals from later implementation and experimental findings.

## Status and errata

### Mathematical scope

Several derivations and optimisation proposals remain incomplete. The report describes a broader research programme than the scalar lifting transforms in this repository. In particular, the discussion of multiwavelets and temporal transforms does not establish that a complete video codec is available.

### Transform coefficients and compatibility

In the [historical implementation](https://github.com/mousomer/xyntific/tree/ef34759504741ce8ee3d45b38c84dde480f27267), the vertical vector lifting path omitted scaling factors applied by the row transform. This affected normalised two-dimensional coefficients, including CDF 9/7. A forward and inverse transform could still reconstruct the image because the two operations used the same convention. To detect the difference, compare coefficients with independent one-dimensional transforms along both axes.

A later experimental revision corrected the scaling. This publication leaves the historical code unchanged. Headerless files do not record the scaling convention. Decode older files with the revision that produced them, or regenerate the coefficients from the original images before comparing results. The draft's discussion of arbitrary lengths also does not imply support for every data type and layout. Double-precision inverse transforms and nontrivial integer vector packing remain limitations of the later work.

### Compression results and later experiments

Later experiments measured tree structure and zerotree statistics. Those measurements alone cannot establish the bit rate required for a given reconstruction quality or reproduce the draft's image and video compression results. Embedded coding, temporal transforms and filter optimisation require separate evaluation.

A 2026 review identified issues in the later test harness. Some summaries treated empty groups as zero, pooled raw and normalised coefficients, or combined one- and two-dimensional results. The review also found that the threshold sweep missed fine-scale behaviour and that one impulse test repeated the wrong position. These findings concern the later experiments. Revised synthetic tests leave performance on natural images open.

## Archive details

The date above comes from the cover. The original PDF is unchanged (654,053 bytes).

SHA-256 `ddd4484b730e1b4db1154b8da6371071098fdd3ff8be8b91716b4feaa09ce369`
