- **The PEtab mapping table now names a species as BioNetGen does.** When a condition set a
  species amount, the exporter copied the species as the job wrote it, such as `Lig(s~u,b)@c`,
  but PEtab requires the name in the network BioNetGen generates, here `@c::Lig(b,s~u)`, so
  other PEtab tools could not find the species. The exporter now asks BNG2.pl for each name,
  so exporting such a job needs BioNetGen. Two spellings of one species now share one mapping
  row, and a species BNG2.pl cannot find is refused by name. A gradient fit on bngsim now
  accepts a fixed species written with its `$`, as the network file and an imported job write
  it; it used to refuse the job.
