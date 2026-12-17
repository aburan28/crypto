// Compile with g++ -std=c++17 -O2 -Wall -Wextra -pedantic check.cpp
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
using namespace std;
using Triple = array<long long,3>;

void require(bool ok) {
    if (!ok) throw logic_error("permutation bound failed");
}

long long det(Triple w, Triple v) {
    return abs(w[0]*v[1]-w[1]*v[0]);
}

// Enumerate all length-eight strings with consecutive uses of a label
// at least five positions apart. Check the forced repetitions directly.
int visit(array<int,8>& word, int i, int labels) {
    if (i==8) {
        for (int j=0; j<3; ++j) require(word[j]==word[j+5]);
        return 1;
    }
    int total=0;
    for (int c=0; c<labels; ++c) {
        if (find(word.begin()+max(0,i-4),word.begin()+i,c)!=word.begin()+i) continue;
        word[i]=c;
        total+=visit(word,i+1,labels);
    }
    return total;
}

int main() {
    array<int,8> word{};
    require(visit(word,0,5)==120);
    require(visit(word,0,4)==0);
    int cases=0;
    for (long long s=1; s<=512; ++s)
        for (long long p=0; 2*p<=s; ++p) {
            long long q=s-p;
            Triple w{p,q,-s};
            long long cycle=p*p+p*q+q*q;
            array<long long,5> expected{(q-p)*s,q*(s+p),p*(s+q),cycle,cycle};
            array<long long,5> actual{};
            array<int,3> perm{0,1,2};
            int i=0;
            while (next_permutation(perm.begin(),perm.end())) {
                Triple v{w[perm[0]],w[perm[1]],w[perm[2]]};
                auto d=det(w,v);
                require(2*d<=3*q*s);
                actual[i++]=d;
            }
            sort(expected.begin(),expected.end());
            sort(actual.begin(),actual.end());
            require(actual==expected);
            if (actual[0]>0)
                for (int j=0; j<5; ++j)
                    if (5*actual[j]>6*q*s)
                        require(count(actual.begin(),actual.end(),actual[j])<=2);
            ++cases;
        }
    cout << "120 forced words, " << cases << " step pairs verified\n";
}
