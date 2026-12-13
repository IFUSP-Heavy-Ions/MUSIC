// Copyright 2018 @ Chun Shen

#include "eos.h"

#include <iostream>
#include <memory>

#include "eos_1DGenerator.h"
#include "eos_4D.h"
#include "eos_EOSQ.h"
#include "eos_UH.h"
#include "eos_WB.h"
#include "eos_best.h"
#include "eos_hotQCD.h"
#include "eos_gp.h"
#include "eos_idealgas.h"
#include "eos_neos.h"
#include "eos_s95p.h"

EOS::EOS(const int eos_id_in) : eos_id(eos_id_in) {
    if (eos_id == 0) {
        eos_ptr = std::unique_ptr<EOS_idealgas>(new EOS_idealgas());
    } else if (eos_id == 1) {
        eos_ptr = std::unique_ptr<EOS_eosQ>(new EOS_eosQ());
    } else if (eos_id >= 2 && eos_id <= 7) {
        eos_ptr = std::unique_ptr<EOS_s95p>(new EOS_s95p(eos_id));
    } else if (eos_id == 8) {
        eos_ptr = std::unique_ptr<EOS_WB>(new EOS_WB());
    } else if (eos_id == 9 || eos_id == 91) {
        eos_ptr = std::unique_ptr<EOS_hotQCD>(new EOS_hotQCD(eos_id));
    } else if (eos_id >= 10 && eos_id <= 14) {
        eos_ptr = std::unique_ptr<EOS_neos>(new EOS_neos(eos_id));
    } else if (eos_id == 17) {
        eos_ptr = std::unique_ptr<EOS_BEST>(new EOS_BEST());
    } else if (eos_id == 19) {
        eos_ptr = std::unique_ptr<EOS_UH>(new EOS_UH());
    } else if (eos_id == 42) {
        eos_ptr = std::unique_ptr<EOS_1DGenerator>(new EOS_1DGenerator(eos_id));
    } else if (eos_id == 20) {
        eos_ptr = std::unique_ptr<EOS_4D>(new EOS_4D());
    } else {
        std::cout << "No EOS for eos_id = " << eos_id << std::endl;
        exit(1);
    }
    eos_ptr->initialize_eos();
    if (!eos_ptr->check_table_seams()) {
        std::cout << "The EoS tables for eos_id = " << eos_id
                  << " do not join up; stopping." << std::endl;
        exit(1);
    }
}

EOS::EOS(const int eos_id_in, const InitData &DATA_in) : eos_id(eos_id_in) {
    if (eos_id == 24) {
        std::unique_ptr<EOS_gp> gp(new EOS_gp(
            eos_id, DATA_in.EOS_gp_l, DATA_in.EOS_gp_sigma, DATA_in.T_sw,
            DATA_in.EOS_gp_type, DATA_in.EOS_gp_sample, DATA_in.gp_type,
            DATA_in.EOS_gp_mean));
        gp->set_table_file(DATA_in.EOS_table_file);
        eos_ptr = std::move(gp);
        eos_ptr->initialize_eos();
    } else {
        EOS other(eos_id_in);
        eos_ptr = std::move(other.eos_ptr);
    }
}
