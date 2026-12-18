import Lake
open Lake DSL

package all_chsh_polytopes where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib AllChshPolytopes where
  roots := #[`AllChshPolytopes]
