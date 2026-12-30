# Viability Dye

Looking a name up in the fluorophore database is slow, and building a
model asks for the same names again and again, so the answer is stored
([`remember`](https://drcytometer.github.io/AutoGating/reference/remember.md)).

## Usage

``` r
is.viability.dye(name, db.file)
```

## Arguments

- name:

  Channel, dye or antigen name.

- db.file:

  Path of the fluorophore database.

## Value

Logical.

## Details

Is a name a viability dye?
