import Lake
open Lake DSL

package "AccelerationTheorem" where
  version := v!"0.1.0"
  keywords := #["math", "lean", "cosmography", "hyperconical"]

require mathlib from git
  "https://github.com/leanprover-community/mathlib4.git" @ "e960b84129b3caf423ecf0ea7409a8758a47012c"

@[default_target]
lean_lib «AccelerationTheorem» where
