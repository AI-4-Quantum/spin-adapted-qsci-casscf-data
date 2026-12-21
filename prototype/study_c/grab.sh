#!/bin/bash
# Stand-in for NECI in `omq neci`: keep RASSCF's NECI input and FCIDUMP of the first call, then fail (the driver stops).
cp neci_call.inp *.FciDmp "$GRAB_DEST"/
exit 1
