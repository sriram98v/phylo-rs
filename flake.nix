{
  description = "phylo: an extensible phylogenetics library written in Rust";

  inputs = {
    nixpkgs.url = "github:nixos/nixpkgs/nixpkgs-unstable";
    flake-parts.url = "github:hercules-ci/flake-parts";
    flake-parts.inputs.nixpkgs-lib.follows = "nixpkgs";
    systems.url = "github:nix-systems/default";
    rust-flake.url = "github:juspay/rust-flake";
    rust-flake.inputs.nixpkgs.follows = "nixpkgs";
  };

  outputs =
    inputs:
    inputs.flake-parts.lib.mkFlake { inherit inputs; } {
      systems = import inputs.systems;

      imports = [
        inputs.rust-flake.flakeModules.default
        inputs.rust-flake.flakeModules.nixpkgs
      ];

      perSystem =
        { self', pkgs, ... }:
        {
          # rust-flake defaults to reading rust-toolchain.toml, which this repo does not have, so the toolchain is pinned here instead: latest stable as of the locked rust-overlay.
          rust-project.toolchain = pkgs.rust-bin.stable.latest.default.override {
            extensions = [
              "rust-src"
              "rust-analyzer"
              "clippy"
              "rustfmt"
            ];
          };

          # rust-flake exposes one package per crate in the workspace, named after the crate.
          packages.default = self'.packages.phylo;

          # rust-flake's shell carries the Rust toolchain (cargo, rustc, clippy, rustfmt, rust-analyzer); this one adds the extra tools CI uses.
          devShells.default = pkgs.mkShell {
            name = "phylo-shell";
            inputsFrom = [ self'.devShells.rust ];
            packages = [
              pkgs.cargo-rdme
            ];
          };
        };
    };
}
