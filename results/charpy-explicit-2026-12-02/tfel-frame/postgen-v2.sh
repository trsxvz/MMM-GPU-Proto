# Experiment: the behaviour class of the example without the reference
# member aliasing its tangent operator (the law does not use it). Run in
# the directory of the generated sources.
h=include/TFEL/Material/IsotropicLinearHardeningPlasticity.hxx
perl -0pi -e 's/,\ndsig_ddeto\(Dt\)//g; s/\/\/! \\brief alias to the tangent operator;\nTangentOperator& dsig_ddeto;\n//' $h
echo "   reference member removed: $(grep -c 'dsig_ddeto' $h) occurrences left"
