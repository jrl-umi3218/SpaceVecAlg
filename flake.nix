{
  description = "SpaceVecAlg";

  inputs = {
    mc-rtc-nix.url = "github:mc-rtc/nixpkgs";
  };

  outputs =
    inputs:
    inputs.mc-rtc-nix.lib.mkFlakoboros inputs (
      { lib, ... }:
      let
        cppStandards = [
          "17"
          "20"
        ];
        mkCppOverlay = std: _final: prev: {
          spacevecalg = prev.spacevecalg.overrideAttrs {
            cmakeFlags = prev.spacevecalg.cmakeFlags ++ [ "-DCMAKE_CXX_STANDARD=${std}" ];
          };
        };
      in
      {
        extraPackages = [ "ninja" ];
        overrideAttrs.spacevecalg = {
          src = lib.cleanSource ./.;
        };
        pyOverrideAttrs.spacevecalg = { };
        extends = lib.foldl' (acc: std: acc // { "cpp${std}" = mkCppOverlay std; }) { } cppStandards;
      }
    );
}
