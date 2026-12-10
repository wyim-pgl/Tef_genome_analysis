#!/bin/bash
ParaFly -c cmd.list -CPU 16
cat blast*.out.tmp > BLASTP.OUT.TMP
rm blast*.out.tmp
