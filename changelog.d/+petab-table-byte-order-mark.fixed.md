- **A PEtab table that starts with a byte-order mark lost its first column on import.** Some
  editors and spreadsheets write this invisible mark at the start of a UTF-8 file. The importer
  took it as part of the first column's name. A required column was refused as missing, and any
  other was dropped with no message, so an experiment could lose its condition or a parameter
  its bound. The mark is now ignored, as libpetab does, in every table.
