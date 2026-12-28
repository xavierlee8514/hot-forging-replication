# Sol | Engineering execution

Given [approved CAD], [press], [material], [solver version], [resource ceiling] and [evaluation gap], create one isolated case directory per variant. Record initial position, particle pitch, mass scaling, die clearance and initial density. Run the starter, save warnings and stop on violated conservation or penetration limits. Log elapsed and engine time separately with cycle count.

Integrate the closing stroke up to first bottom dead center. Export the actual evaluation frame, solver time, particle coordinates and densities. Match the frame gap against the time history. Keep sampled and interpolated quantities separate. Evaluate each critical region using the frozen CAD volume and record the numerator. Retain rejected and aborted runs. Return machine-readable traces, a compact receipt and a one-line disposition per case. Supply an unlabeled evidence bundle to the independent reviewer.
