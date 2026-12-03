# Input File Basics

ICE reads its settings from `input.ini`, in the case directory.

## Rules of the file

An INI file: sections in square brackets, with `key = value` lines inside them.

- A comment line starts with `;`, `#` or `!`. A `;` also ends a value early, so the rest of the line is a comment.
- An unknown key in a section of ICE stops the run and is named: a misspelt key would otherwise be ignored without a
  word. Sections that are not ICE's are left alone, so the file can also hold the settings of other tools.
- The section names and most keys are the same as [MOSE](https://github.com/open-hydra/MOSE)'s.

## A minimal file

```ini
[ICE-Parameters]
time-threshold = 0.125

[ICE-Numerics]
time-scheme          = RK2
cfl                  = 0.5
time-accurate        = true
space-reconstruction = MUSCL
flux-limiter         = vanleer

[ICE-Physics]
drag          = Stokes
heat-transfer = Ranz-Marshall

[ICE-Phase]
density       = 1000
specific-heat = 4184

[ICE-IO]
ic-format   = tecplot ascii
sol-format  = tecplot ascii
shell-diter = 100

[ICE-Family1]
closure = AG
```

Five keys are required: `time-scheme`, `cfl`, `time-accurate`, `space-reconstruction` and `closure`. The
constants of a material have no default: one that its models need must be given. Here that is the density and the
specific heat, which a property table would give instead.

## Where to look next

- [Configure](configure/index.md): how to switch each mode and model on, and what each section holds.
- [Parameter Registry](reference/registry.md): every key, its default and its allowed values.
- [Case Directory](case-directory.md): the other files of a case.
- [Runtime Changes](configure/runtime-changes.md): settings read again during the run.
