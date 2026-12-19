import Lake
open Lake DSL

package rgg_confluence where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib RGGConfluence where
  roots := #[`RGGConfluence]
