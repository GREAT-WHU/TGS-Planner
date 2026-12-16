# Algorithm and representation

The mapper uses original point returns and a matching recorded sensor trajectory
to construct finite continuous terrain surfaces. Internal samples and cells
organize evidence; the saved output is an indexed triangle surface with explicit
contacts, not independent horizontal navigation slices.

Measured returns support local ground models and define finite observed domains.
The trajectory supplies a continuity and executed-passage prior after its ground
reference is associated with observed terrain. It does not make all nearby
space traversable, and the scalar height initialization is not the final ground
height at each trajectory point.

Bounded completion extends compatible surface support and recorded passage where
the selected mechanism admits it. Finite domains, height association and explicit
contact tests constrain the result. Shared topology and meshing maintain common
geometric boundaries; different levels at the same XY retain distinct identities.
Step contacts represent a legal relation between surfaces rather than an
unrestricted union across every nearby height.

Observed returns supply binary obstacle labels. The map stores this classification
once, alongside geometry, source identities and connections. The frontend colors
saved free surfaces cyan and obstacles yellow; color export is not another global
traversability reconstruction. Robot footprint/clearance admission belongs to
the downstream planner.

The surface builder extends the finite-contact pipeline with a measured
tread-height residual correction bounded by local evidence to tighten vertical
alignment between exposed stair returns and the reconstructed surface. See
[INPUTS_AND_OUTPUTS.md](INPUTS_AND_OUTPUTS.md) for the supported input formats
and `.tgs` archive layout.
