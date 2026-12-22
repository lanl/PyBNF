- **PEtab import and export swapped the per-measurement values of an observable's placeholders.**
  PEtab gives the values of a measurement row to the placeholders in the order the observable
  declares them. The importer went by the number in each name, so a problem that declares
  ``observableParameter2_X`` first got the wrong values. The exporter declared the placeholders in
  the order the formula mentions them but wrote the values in the order of the numbers. Both now
  follow the declared order. If you exported a job whose formula mentions a higher-numbered
  placeholder first, export it again. The importer also accepts placeholders with names of their
  own.
