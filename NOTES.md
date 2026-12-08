# Parameter-study implementation notes

## Existing code findings

- The old executable reads `<input_dir>/hetero.bin`, `stressField.bin`, `X0.bin`,
  `Y0.bin`, `Rinis.bin`, and `asperityCount.txt`.
- `hetero.bin` is a 256 x 256 small map in the old workflow. It is written Fortran
  order and the old Fortran reader expects real(8).
- Old coordinates are grid/array coordinates and are passed to the friction
  nucleation routine. The old cut routine is not used in the default old path.
- The old magnitude is the code's existing moment/magnitude calculation:
  `Mw = (log10(M0) - 9.1) / 1.5`, with `M0 = 16/7 * stress_drop * r^3`
  in the existing Python magnitude conversion.
- The old runaway check is `icheck3`, set when at least 10% of the 256 x 256
  boundary-cell count is moving.

## Ambiguities and unavailable discovery

No `heterogeneity/map_density_*` folders exist in this checkout, so their exact
map/list file names, dtypes, memory order and coordinate conventions could not
be determined. `config.json` deliberately leaves all such fields null and
`dens_values` empty. This is an explicit TODO, not a guessed value. On the
cluster, run `scripts/check_maps.py` only after discovery fills `config.json`.

The new frame convention is exactly:
`iw(a)=modulo(ix-n/2+a-2,m)+1`,
`jw(a)=modulo(iy-n/2+a-2,m)+1`.
Coordinates in case files are 1-based int32 global grid indices. Python rounds
source coordinates to the nearest integer, adds a 1-based offset for
`grid_index_0`, and wraps with `((i-1) mod m)+1`. The old code path is not
rewritten and remains selected when `case.nml` is absent.

## Build

The existing build uses the Makefile. Example local build command:

```sh
make -C Numerics_with_Fortran MACHINE=local COMPILER=gfortran
```

The exact NVHPC build command is kept in the Makefile:
`make MACHINE=cluster COMPILER=nvfortran`.
