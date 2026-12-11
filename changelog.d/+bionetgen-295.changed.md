- **PyBNF is now tested with BioNetGen 2.9.5.** CI, the Docker image, the installation guide
  and the example READMEs move from 2.9.3 to 2.9.5, and CI and the Docker build check the
  download's checksum. 2.9.4 fixed bugs that PyBNF guards against, and the tests that run
  BNG2.pl now accept either release. PyBNF still refuses `-2^x` and an `if()` whose condition
  is not a comparison, because BioNetGen 2.9.3 and earlier give them a different value; those
  messages now say which releases are affected.
