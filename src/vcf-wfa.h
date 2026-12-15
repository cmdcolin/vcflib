/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2023 Erik Garrison
    Copyright © 2020-2023 Pjotr Prins

    This software is published under the MIT License. See the LICENSE file.
*/

#pragma once

#include <wavefront/wfa.hpp>

namespace vcflib {

struct WfaChainOptions {
    // Records whose REF or longest ALT reaches this length align each ALT to
    // the most similar allele already aligned instead of always to REF, then
    // carry that alignment over to REF. 0 turns this off.
    size_t minLength = 0;
    // An alignment to REF is given up once its score passes the cost of one
    // gap covering the length difference by this much, and the allele is
    // aligned piecewise between k-mers it shares uniquely with REF; a piece
    // that still passes the limit is written as one replacement. 0 means no
    // limit.
    int maxScore = 0;
};

class WfaVariant : public Variant
{

public:
    WfaVariant(VariantCallFile& v) : Variant(v)
      { };

    map<string, pair<vector<VariantAllele>,bool> > wfa_parsedAlternates(
           bool includePreviousBaseForIndels = false,
           bool useMNPs = false,
           bool useEntropy = false,
           string flankingRefLeft = "",
           string flankingRefRight = "",
           wavefront_aligner_attr_t* wfaParams = NULL,
           int invKmerLen = 17,
           int invMinLen = 1000,
           int threads = 1,
           bool debug = false,
           const WfaChainOptions* chainOptions = nullptr);
};

}
