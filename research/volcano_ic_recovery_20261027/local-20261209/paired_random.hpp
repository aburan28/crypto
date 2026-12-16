#pragma once
#include <openssl/hmac.h>
#include <array>
#include <map>
#include <sstream>

// HMAC-SHA256 counter streams, keyed by a private OS-entropy master seed.
// Curve ID is deliberately absent: corresponding generators are paired.
class PairedRandom {
    std::array<unsigned char,32> key{};
    std::map<std::string,U> counters;
    Journal& journal;
    U index=0;
    static std::array<unsigned char,32> mac(const std::array<unsigned char,32>& k,const std::string& text) {
        std::array<unsigned char,32> result{};unsigned length=0;
        require(HMAC(EVP_sha256(),k.data(),int(k.size()),reinterpret_cast<const unsigned char*>(text.data()),text.size(),result.data(),&length)!=nullptr&&length==32,"HMAC-SHA256 failed");return result;
    }
    static std::string be(U value){std::string out(8,'\0');for(int i=0;i<8;++i)out[7-i]=char(value>>(8*i));return out;}
public:
    PairedRandom(const std::string& seed_path,U generator,Journal& log):journal(log) {
        std::ifstream f(seed_path);std::string seed;require(bool(std::getline(f,seed))&&seed.size()==64&&f.peek()==std::char_traits<char>::eof(),"expected one 256-bit lowercase hex seed line");
        std::array<unsigned char,32> master{};
        auto nibble=[](char c)->unsigned{require((c>='0'&&c<='9')||(c>='a'&&c<='f'),"seed hex syntax");return unsigned(c<='9'?c-'0':c-'a'+10);};
        for(std::size_t i=0;i<32;++i)master[i]=static_cast<unsigned char>((nibble(seed[2*i])<<4)|nibble(seed[2*i+1]));
        std::string domain="volcano.local.20261209/group/v1";domain.push_back('\0');key=mac(master,domain+be(generator));
    }
    U word(const std::string& scope,U counter)const {
        auto bytes=mac(key,scope+std::string(1,'\0')+be(counter));U out=0;
        for(int i=0;i<8;++i)out|=U(bytes[i])<<(8*i);
        return out;
    }
    U below(U bound,const std::string& scope) {
        require(bound>0,"zero random bound");U threshold=U(-bound)%bound;
        for(;;){require(counters[scope]!=std::numeric_limits<U>::max(),"random stream exhausted");U counter=counters[scope]++,value=word(scope,counter);bool accept=value>=threshold;
            journal.write({{"kind","random_word"},{"index",index++},{"scope",scope},{"stream_counter",counter},{"bound",std::to_string(bound)},{"threshold",std::to_string(threshold)},{"word",std::to_string(value)},{"accepted",accept}});
            if(accept)return value%bound;
        }
    }
};
