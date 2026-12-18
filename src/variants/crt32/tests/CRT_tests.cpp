#include "CRT_tests.h"
#include "rlwe-okvs/sspmt.h"
#include "rlwe-okvs/okvs.h"
#include "seal/compositebgv.h"
#include "seal/util/ntt.h"
#include "seal/util/uintarithsmallmod.h"
#include "seal/util/polyarithsmallmod.h"
#include <algorithm>
#include <iostream>
#include <numeric>
#include <sstream>

using namespace seal;
using namespace rlweOkvs;
namespace {
void check(bool value, const char* message) { if (!value) throw std::runtime_error(message); }
uint64_t mod128(__uint128_t value, uint64_t modulus) { return uint64_t(value % modulus); }
}
void crt_unit_test(const oc::CLP&) {
    sspmtParams params;
    params.initialize(1U << 22);
    check(params.hePlainCrt, "2^22 defaults to CRT plaintext");
    const uint64_t P = params.resolvePlainModulus().value();
    check(P > (uint64_t(1) << 62) && P < (uint64_t(1) << 63), "P security/overflow bounds");
    check(params.equalityBitLength(1U<<22) == 63, "CRT equality truncation");
    EncryptionParameters he(scheme_type::bgv);
    he.set_poly_modulus_degree(8192);
    he.set_coeff_modulus(CoeffModulus::Create(8192, params.heCoeffModulus));
    params.configurePlainModulus(he);
    SEALContext context(he, true, sec_level_type::tc128);
    check(context.parameters_set(), context.parameter_error_message());
    check(context.first_context_data()->qualifiers().using_batching, "CRT batching unavailable");
    const size_t N = 8192, H = N/2;
    const Modulus product(P);
    oc::PRNG random(oc::block(0x13528fd, 64), 32);
    const uint64_t edge[] = {0,1,params.crtFactors[0],params.crtFactors[1],P/2,P/2+1,P-2,P-1};
    for (size_t i=0; i<10000; ++i) {
        uint64_t a = i<8 ? edge[i] : PrimeFieldOkvs::uniformResidue(random,P);
        uint64_t b = i<8 ? edge[7-i] : PrimeFieldOkvs::uniformResidue(random,P);
        check(util::add_uint_mod(a,b,product)==mod128(__uint128_t(a)+b,P), "63bit add");
        check(util::sub_uint_mod(a,b,product)==mod128(__uint128_t(a)+P-b,P), "63bit subtract");
        check(util::multiply_uint_mod(a,b,product)==mod128(__uint128_t(a)*b,P), "63bit multiply");
        util::MultiplyUIntModOperand operand; operand.set(b,product);
        check(util::multiply_uint_mod(a,operand,product)==mod128(__uint128_t(a)*b,P), "63bit precomputed multiply");
    }
    BatchEncoder encoder(context);
    Evaluator evaluator(context);
    KeyGenerator generator(context);
    SecretKey secret=generator.secret_key(); PublicKey publicKey;
    generator.create_public_key(publicKey);
    GaloisKeys galois;
    generator.create_galois_keys(std::vector<int>{1,0},galois);
    Encryptor symmetric(context,secret), asymmetric(context,publicKey);
    Decryptor decryptor(context,secret);
    std::vector<uint64_t> values(N), decoded, factor(N), expected;
    for (size_t i=0; i<N; ++i) {
        values[i]=i<8 ? edge[i] : PrimeFieldOkvs::uniformResidue(random,P);
        factor[i]=i<8 ? edge[7-i] : PrimeFieldOkvs::uniformResidue(random,P);
    }
    Plaintext plain, multiplier, recovered;
    encoder.encode(values,plain); encoder.decode(plain,decoded);
    check(decoded==values,"CRT batch boundary roundtrip");
    // Independent centered-lift oracle: check every RNS coefficient after INTT.
    Plaintext lifted; util::crt_plain_lift(plain,*context.first_context_data(),lifted);
    for (size_t j=0; j<context.first_context_data()->parms().coeff_modulus().size(); ++j) {
        auto q=context.first_context_data()->parms().coeff_modulus()[j].value();
        auto copy=std::vector<uint64_t>(lifted.data()+j*N,lifted.data()+(j+1)*N);
        util::inverse_ntt_negacyclic_harvey(copy.data(),context.first_context_data()->small_ntt_tables()[j]);
        for (size_t i=0;i<N;++i) {
            __int128 centered=plain[i]; if (plain[i] >= (P+1)/2) centered-=P;
            __int128 residue=centered%q; if(residue<0)residue+=q;
            check(copy[i]==uint64_t(residue),"independent CRT centered lift");
        }
    }
    // Explicit lift thresholds, including q, 2q, P/2 and their signed partners.
    for (auto data : {context.first_context_data(), context.key_context_data()}) {
        Plaintext coefficients; coefficients.resize(N);
        std::vector<uint64_t> boundaries{0,1,P-1,P/2,P/2+1};
        for (const auto& modulus : data->parms().coeff_modulus()) {
            const auto q=modulus.value();
            for(unsigned k=1;k<=3;++k)for(int delta=-1;delta<=1;++delta) {
                uint64_t value=k*q+delta;
                if(value<P) {boundaries.push_back(value);boundaries.push_back(P-1-value);}
            }
        }
        for(size_t i=0;i<N;++i) coefficients[i]=i<boundaries.size()?boundaries[i]:PrimeFieldOkvs::uniformResidue(random,P);
        Plaintext transformed;util::crt_plain_lift(coefficients,*data,transformed);
        Plaintext scalar;util::crt_plain_lift_scalar(coefficients,*data,scalar);
        check(scalar.coeff_count()==transformed.coeff_count() &&
              std::equal(scalar.data(),scalar.data()+scalar.coeff_count(),transformed.data()),
              "scalar/vector lift differs");
        Plaintext alias = coefficients;util::crt_plain_lift(alias,*data,alias);
        check(alias.coeff_count()==transformed.coeff_count() &&
              std::equal(alias.data(),alias.data()+alias.coeff_count(),transformed.data()),
              "aliased reverse-limb lift differs");
        for(size_t shortCount : {size_t(0),size_t(1),size_t(7),size_t(9),size_t(8191)}) {
            Plaintext shortInput;shortInput.resize(shortCount);
            for(size_t i=0;i<shortCount;++i)shortInput[i]=coefficients[i];
            Plaintext shortVector,shortScalar,shortAlias=shortInput;
            util::crt_plain_lift(shortInput,*data,shortVector);
            util::crt_plain_lift_scalar(shortInput,*data,shortScalar);
            util::crt_plain_lift(shortAlias,*data,shortAlias);
            check(std::equal(shortVector.data(),shortVector.data()+shortVector.coeff_count(),shortScalar.data()) &&
                  std::equal(shortVector.data(),shortVector.data()+shortVector.coeff_count(),shortAlias.data()),
                  "short/zero/unaligned scalar-vector alias lift differs");
        }
        for(size_t j=0;j<data->parms().coeff_modulus().size();++j) {
            const auto q=data->parms().coeff_modulus()[j].value();
            std::vector<uint64_t> actual(transformed.data()+j*N,transformed.data()+(j+1)*N);
            util::inverse_ntt_negacyclic_harvey(actual.data(),data->small_ntt_tables()[j]);
            for(size_t i=0;i<N;++i) {
                __int128 signedValue=coefficients[i];if(coefficients[i]>P/2)signedValue-=P;
                __int128 expectedResidue=signedValue%q;if(expectedResidue<0)expectedResidue+=q;
                check(actual[i]==uint64_t(expectedResidue),"bounded/fallback lift threshold oracle");
            }
        }
    }
    encoder.encode(factor,multiplier);
    size_t checked=0;
    auto verify=[&](const Ciphertext& ct,const std::vector<uint64_t>& target,const char* msg) {
        decryptor.decrypt(ct,recovered); encoder.decode(recovered,decoded); check(decoded==target,msg);
        // Reconstruct phase with an independent Garner CRT in custom SEAL,
        // instead of the ordinary RNSBase::compose used by decrypt().
        const auto data=context.get_context_data(ct.parms_id());
        const auto& moduli=data->parms().coeff_modulus();
        std::vector<uint64_t> phase(N*moduli.size());
        for(size_t j=0;j<moduli.size();++j) {
            util::dyadic_product_coeffmod(ct.data(1)+j*N,secret.data().data()+j*N,N,moduli[j],phase.data()+j*N);
            util::add_poly_coeffmod(phase.data()+j*N,ct.data(0)+j*N,N,moduli[j],phase.data()+j*N);
            util::inverse_ntt_negacyclic_harvey(phase.data()+j*N,data->small_ntt_tables()[j]);
        }
        Plaintext reference;
        util::crt_decrypt_phase(phase.data(),*data,ct.correction_factor(),reference,nullptr,true);
        encoder.decode(reference,decoded);check(decoded==target,"independent Garner decrypt");
        checked+=N;
    };
    for (unsigned kind=0;kind<2;++kind) {
        Ciphertext base; if(kind) asymmetric.encrypt(plain,base); else symmetric.encrypt_symmetric(plain,base);
        verify(base,values,"CRT encryption");
        Ciphertext ct=base;
        evaluator.rotate_rows_inplace(ct,1,galois);
        expected.resize(N);
        for(size_t row=0;row<2;++row)for(size_t col=0;col<H;++col) expected[row*H+col]=values[row*H+(col+1)%H];
        verify(ct,expected,"CRT row rotation");
        evaluator.rotate_columns_inplace(ct,galois);std::rotate(expected.begin(),expected.begin()+H,expected.end());
        verify(ct,expected,"CRT column rotation");
        evaluator.multiply_plain_inplace(ct,multiplier);
        for(size_t i=0;i<N;++i)expected[i]=mod128(__uint128_t(expected[i])*factor[i],P);
        verify(ct,expected,"CRT multiply after rotation");
        evaluator.rotate_rows_inplace(ct,1,galois);
        for(size_t row=0;row<2;++row) std::rotate(expected.begin()+row*H,expected.begin()+row*H+1,expected.begin()+(row+1)*H);
        verify(ct,expected,"CRT output-wrap order");
        evaluator.mod_switch_to_next_inplace(ct);
        verify(ct,expected,"CRT return-level modulus switch");
        // Rotation at the returned level exercises key digit truncation too.
        evaluator.rotate_columns_inplace(ct,galois);std::rotate(expected.begin(),expected.begin()+H,expected.end());
        verify(ct,expected,"CRT return-level column rotation");
        Ciphertext mask;asymmetric.encrypt_zero(ct.parms_id(),mask);
        mask.correction_factor()=ct.correction_factor();evaluator.add_plain_inplace(mask,plain);
        evaluator.add_inplace(ct,mask);
        for(size_t i=0;i<N;++i)expected[i]=mod128(__uint128_t(expected[i])+values[i],P);
        verify(ct,expected,"CRT mask correction factor");
        std::stringstream stream;ct.save(stream);Ciphertext loaded;loaded.load(context,stream);verify(loaded,expected,"CRT ciphertext wire roundtrip");
    }
    std::stringstream parameterWire;he.save(parameterWire);EncryptionParameters loadedHe;loadedHe.load(parameterWire);
    check(loadedHe.parms_id()==he.parms_id() && loadedHe.plain_modulus_product()==P,"CRT parameter wire roundtrip");
    PrimeFieldOkvs okvs;okvs.init(512,2048,32,product);okvs.setRowMapSeed(oc::block(12,34));
    std::vector<oc::block> keys(512);random.get(keys.data(),keys.size());
    std::vector<uint64_t> payload(512),encoded,output(512);
    for(size_t i=0;i<payload.size();++i)payload[i]=i<8?edge[i]:PrimeFieldOkvs::uniformResidue(random,P);
    check(okvs.encode(keys,payload,encoded),"CRT factor OKVS rank");okvs.decode(keys,encoded,output);
    check(output==payload,"CRT full-product OKVS values incl nonunits");
    std::cout<<"CRT_CHECK exact=pass arithmetic_trials=10000 batch_slots="<<N
             <<" he_checked_slots="<<checked<<" okvs_rows="<<keys.size()
             <<" plaintext_product="<<P<<" plaintext_bits=63 equality_bits=63"
             <<" lift_scalar_simd_alias_equivalence=pass rotations=row_column_fresh_and_returned reference=independent_garner_and_u128 tc128=pass"<<std::endl;
}
