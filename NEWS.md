# sncRNAActivity 0.1.1

- Correct the orientation of canonical A1 motifs in 5′ to 3′ target sequences. See [Grimson et al. (2007), Figure 1](https://doi.org/10.1016/j.molcel.2007.06.017).
- Check duplicate identifiers and conflicting transcript mappings. Filter for expressed genes before limiting ranked targets.
- Invalidate incompatible caches, including changes to motif patterns or weights under an existing model name.
- Preserve expression-column names and avoid reporting unpaired permutation tests with insufficient or overlapping replicate IDs.
- Use sncTraceR as the project title while keeping the `sncRNAActivity` package name and exported function names.
