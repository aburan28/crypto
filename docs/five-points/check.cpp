#include <iostream>
#include <cassert>
#include <algorithm>
#include <array>
using namespace std;
// Direct finite-field checks. No polynomial chart parameterizations.
int main(){
    for(int p:{37,61}){
        int inv[64]={};
        for(int i=1;i<p;i++)for(int j=1;j<p;j++)if(i*j%p==1)inv[i]=j;
        int sets=0,exceptions=0,full=0,mixed=0,multi=0;
        int z[5];
        for(z[0]=2;z[0]<p;z[0]++)for(z[1]=z[0]+1;z[1]<p;z[1]++)
        for(z[2]=z[1]+1;z[2]<p;z[2]++)for(z[3]=z[2]+1;z[3]<p;z[3]++)
        for(z[4]=z[3]+1;z[4]<p;z[4]++){
            ++sets;
            int r[10],t[10],mask[10],g[10],n=0;
            for(int i=0;i<5;i++)for(int j=i+1;j<5;j++){
                int a=z[i]*inv[z[j]]%p,b=(p+1-z[i])*inv[p+1-z[j]]%p;
                r[n]=min(a,inv[a]);t[n]=min(b,inv[b]);
                mask[n]=(1<<i)|(1<<j);
                g[n]=n;
                for(int k=0;k<n;k++)if(r[k]==r[n]||t[k]==t[n]){
                    int prev=g[k];
                    for(int q=0;q<=n;q++)if(g[q]==prev)g[q]=g[n];
                }
                n++;
            }
            for(int h=0;h<n;h++)if(g[h]==h){
                int points=0,m=0,s=0,c=0;
                bool payment=false;
                for(int i=0;i<n;i++)if(g[i]==h){
                    points|=mask[i];m++;
                    if(r[i]==p-1||t[i]==p-1)s++;
                    for(int j=0;j<i;j++)if(r[i]==r[j]&&t[i]==t[j]){
                        c++;
                        for(int k=0;k<n;k++)if(g[k]!=h)
                            for(int l=0;l<k;l++)if(g[l]!=h && !(mask[k]&mask[l])
                                && (mask[k]|mask[l])==(mask[i]|mask[j]))payment=true;
                    }
                }
                if(points!=31)continue;
                if(!c&&m==10){
                    full++;
                    int row=0,col=0;
                    for(int i=0;i<n;i++)if(r[i]!=p-1&&t[i]!=p-1){
                        bool x=false,y=false;
                        for(int j=0;j<n;j++){
                            x|=r[j]==p-1&&t[i]==t[j];
                            y|=t[j]==p-1&&r[i]==r[j];
                        }
                        row+=!x;col+=!y;
                    }
                    assert(max(row,col)>=2);
                }
                if(c==1&&s){
                    mixed++;
                    if(!payment||(s>1&&m>7))exceptions++;
                }
                if(c>=2){
                    multi++;
                    assert(c==2&&!s&&payment);
                }
            }
        }
        assert(exceptions==(p==37?12:0));
        cout<<"prime "<<p<<" supports "<<sets<<" full "<<full
            <<" mixed "<<mixed<<" multiple "<<multi<<" exceptions "<<exceptions<<"\n";
    }
}
