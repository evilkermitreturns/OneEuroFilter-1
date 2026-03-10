/* -*- coding: utf-8 -*-
 *
 * OneEuroFilter.h — Header-only C++ implementation
 *
 * Based on the 1€ Filter by Casiez, Roussel, Vogel (CHI 2012)
 * Original authors: Nicolas Roussel, Géry Casiez
 *
 * This variant: header-only, value types (no heap allocation),
 * suitable for embedding in projects without separate compilation.
 *
 * Copyright 2019 Inria (original), 2026 evilkermitreturns (header-only adaptation)
 *
 * BSD License https://opensource.org/licenses/BSD-3-Clause
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 *  1. Redistributions of source code must retain the above copyright notice, this list of conditions
 * and the following disclaimer.
 *
 * 2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions
 * and the following disclaimer in the documentation and/or other materials provided with the distribution.
 *
 * 3. Neither the name of the copyright holder nor the names of its contributors may be used to endorse or
 * promote products derived from this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES,
 * INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
 * SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
 * CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */

#pragma once

#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// -----------------------------------------------------------------

typedef double TimeStamp ; // in seconds
static const TimeStamp UndefinedTime = -1.0 ;

// -----------------------------------------------------------------

class LowPassFilter {
    double y_ = 0.0, s_ = 0.0, a_ = 0.5;
    bool initialized_ = false;

public:
    LowPassFilter() = default;

    explicit LowPassFilter(double alpha, double initval = 0.0)
        : y_(initval), s_(initval), a_(alpha) {
        if (a_ <= 0.0 || a_ > 1.0)
            throw std::range_error("alpha should be in (0.0., 1.0]");
    }

    double filter(double value) {
        if (initialized_) {
            s_ = a_ * value + (1.0 - a_) * s_;
        } else {
            s_ = value;
            initialized_ = true;
        }
        y_ = value;
        return s_;
    }

    double filterWithAlpha(double value, double alpha) {
        a_ = alpha;
        return filter(value);
    }

    bool hasLastRawValue() const { return initialized_; }
    double lastRawValue() const { return y_; }
    double lastFilteredValue() const { return s_; }
};

// -----------------------------------------------------------------

class OneEuroFilter {
    double freq_;
    double mincutoff_;
    double beta__;
    double dcutoff_;
    LowPassFilter x_, dx_;
    TimeStamp lasttime_;

    double alpha(double cutoff) const {
        double te = 1.0 / freq_;
        double tau = 1.0 / (2.0 * M_PI * cutoff);
        return 1.0 / (1.0 + tau / te);
    }

public:
    OneEuroFilter(double freq,
                  double mincutoff = 1.0, double beta_ = 0.0, double dcutoff = 1.0)
        : freq_(freq), mincutoff_(mincutoff), beta__(beta_), dcutoff_(dcutoff)
        , lasttime_(UndefinedTime) {
        if (freq <= 0)
            throw std::range_error("freq should be > 0");
        if (mincutoff <= 0)
            throw std::range_error("mincutoff should be > 0");
        if (dcutoff <= 0)
            throw std::range_error("dcutoff should be > 0");
        x_ = LowPassFilter(alpha(mincutoff_));
        dx_ = LowPassFilter(alpha(dcutoff_));
    }

    double filter(double value, TimeStamp timestamp = UndefinedTime) {
        if (lasttime_ != UndefinedTime && timestamp != UndefinedTime)
            freq_ = 1.0 / (timestamp - lasttime_);
        lasttime_ = timestamp;

        double dvalue = x_.hasLastRawValue()
            ? (value - x_.lastFilteredValue()) * freq_
            : 0.0;
        double edvalue = dx_.filterWithAlpha(dvalue, alpha(dcutoff_));

        double cutoff = mincutoff_ + beta__ * std::fabs(edvalue);
        return x_.filterWithAlpha(value, alpha(cutoff));
    }

    void setFrequency(double f) {
        if (f <= 0) throw std::range_error("freq should be > 0");
        freq_ = f;
    }

    void setMinCutoff(double mc) {
        if (mc <= 0) throw std::range_error("mincutoff should be > 0");
        mincutoff_ = mc;
    }

    void setBeta(double b) { beta__ = b; }

    void setDerivateCutoff(double dc) {
        if (dc <= 0) throw std::range_error("dcutoff should be > 0");
        dcutoff_ = dc;
    }
};

// -----------------------------------------------------------------
