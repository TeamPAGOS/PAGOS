# Legacy code

Not part of the PAGOS package: nothing here is installed, imported or tested.

- `old_*.py`: the previous Pint-based system (`old_core`, `old_gas`, `old_water`,
  `old_units`, `old_constants`), replaced by the AST-based `core`, `gas`, `water`,
  `units` and `constants` in `src/pagos`. Kept for reference only.
- `gui/`: the GUI, which still uses the old system (and imports names that no
  longer exist). To be ported to the new system.
- `DELETE ME test_possibly_iterable.py`: a test of old_core functionality.

The imports in these files still refer to `pagos.old_*` and `pagos.gui`, as they
were written.
