#include <iostream>
#include <fstream>
#include <filesystem>
#include <sstream>
#include <vector>
#include <array>
#include <cstdint>
#include <string>
#include <stdexcept>
#include <unordered_map>
#include <algorithm>
#include <mutex>
#include <thread>
#include <getopt.h>
#include <climits>
#include <cstdlib>
#include <zlib.h>
#include <unistd.h>
#include <zlib.h>
#include <cstring>
#include <cmath>
#include <memory>

// Structure to hold adapter information and statistics
struct AdapterInfo {
    std::string name;
    std::string sequence;
    size_t trimCount = 0;
    
    AdapterInfo(const std::string& n, const std::string& s) : name(n), sequence(s) {}
};

// ═══ ジャンクション救済(-J): 学習したアダプター/インサート境界で -m 未満の短い残存を切る ═══
// 「トリム空間」= forwardTrim が見る向き(5'側はリードそのもの、3'側は逆相補)。どちらも
// 「アダプター → インサート」の並びになるので、5'/3'・R1/R2 由来の境界を1つの辞書で共有する。
//   キー : 切断位置直後のインサート k-mer(2bit, k<=32)
//   ctx  : 切断位置直前の実塩基(位置 i = 切断位置から i+1 塩基上流, 2bit)。学習時は位置ごとに塩基を
//          数え(飽和加算=入力順・スレッド数に依存しない)、各位置で最多塩基が 80% 以上を占める範囲を
//          境界から連続して採用(読み間違いの散発的な食い違いでは短くならない)
//   veto : 境界をまたぐ(= 上流がゲノム)リードで、上流が ctx と末尾 g 塩基一致し g+1 塩基目で
//          確実に食い違ったもの → 残存長 p<=g はゲノムと区別できないので救済しない
static constexpr int kJCtxSlots = 24;   // ctx の最大長(救済の最大長 maxP は min(m-1, 23)、ctx は maxP+8 まで)
struct JEntry { uint64_t ctx = 0; uint32_t count = 0; uint8_t len = 0; uint8_t veto = 0; };
struct JLearn { uint32_t count = 0; uint8_t cnt[kJCtxSlots * 4] = {}; };   // 位置×塩基の出現数(255 で飽和)
using JLearnMap = std::unordered_map<uint64_t, JLearn>;
static inline void jLearnAdd(JLearn& d, uint64_t ctx, int len) {
    ++d.count;
    for (int i = 0; i < len; ++i) { uint8_t& c = d.cnt[i * 4 + ((ctx >> (2 * i)) & 3)]; if (c < 255) ++c; }
}
static inline void jLearnMerge(JLearn& d, const JLearn& s) {
    d.count += s.count;
    for (int z = 0; z < kJCtxSlots * 4; ++z) { const int v = d.cnt[z] + s.cnt[z]; d.cnt[z] = static_cast<uint8_t>(v > 255 ? 255 : v); }
}
// 位置 0 から順に「最多塩基が 80% 以上」を満たす限り延ばした合意配列
static inline JEntry jConsensus(const JLearn& L, int ctxMax) {
    JEntry e; e.count = L.count;
    for (int i = 0; i < ctxMax; ++i) {
        int best = -1, bc = 0, tot = 0, second = 0;
        for (int b = 0; b < 4; ++b) {
            const int c = L.cnt[i * 4 + b]; tot += c;
            if (c > bc) { second = bc; bc = c; best = b; } else if (c > second) second = c;
        }
        if (bc == 0 || bc * 5 < tot * 4 || (bc == 255 && second == 255)) break;
        e.ctx |= static_cast<uint64_t>(best) << (2 * i);
        e.len = static_cast<uint8_t>(i + 1);
    }
    return e;
}
using JMap = std::unordered_map<uint64_t, JEntry>;
struct JunctionCfg {
    bool enable = false;
    int k = 30;            // -j
    int minSupport = 2;    // -c
    int minResidual = 1;   // -P
    bool veto = true;      // -V で無効
};
struct RecState { uint32_t a = 0, b = 0; uint8_t f = 0; };   // 最終配列 = 正規化(orig[a,b)), f: bit0=5'本切断 bit1=3'本切断
struct RecPair { RecState m[2]; };
static inline int jb2(char c) {
    switch (c) { case 'A': case 'a': return 0; case 'C': case 'c': return 1;
                 case 'G': case 'g': return 2; case 'T': case 't': return 3; default: return -1; }
}
static inline bool jEncKey(const std::string& s, size_t p, int k, uint64_t& code) {
    if (p + static_cast<size_t>(k) > s.size()) return false;
    uint64_t v = 0;
    for (int i = 0; i < k; ++i) { const int b = jb2(s[p + i]); if (b < 0) return false; v = (v << 2) | static_cast<uint64_t>(b); }
    code = v; return true;
}
// s[end-1], s[end-2], ... を最大 maxLen 塩基(非ACGTで打ち切り)
static inline int jPackCtx(const std::string& s, size_t end, int maxLen, uint64_t& ctx) {
    ctx = 0; int i = 0;
    for (; i < maxLen && static_cast<size_t>(i) < end; ++i) {
        const int b = jb2(s[end - 1 - i]); if (b < 0) break;
        ctx |= static_cast<uint64_t>(b) << (2 * i);
    }
    return i;
}
// reverseComplement を2回かけたのと同じ正規化(大文字化・U→T・非IUPAC→N)
static inline char jNorm(char c) {
    c = static_cast<char>(toupper(static_cast<unsigned char>(c)));
    switch (c) {
        case 'A': case 'C': case 'G': case 'T': case 'R': case 'Y': case 'K': case 'M':
        case 'S': case 'W': case 'B': case 'D': case 'H': case 'V': case 'N': return c;
        case 'U': return 'T';
        default: return 'N';
    }
}

class AdapterTrimmer {
private:
    struct TrimmedRead {
        std::string sequence;
        std::string quality;
        int trimmedAdapterIndex = -1;
        size_t cut = 0;          // forwardTrim で先頭から切った長さ(-J 用。従来動作には影響しない)
    };

    std::vector<AdapterInfo> adapterArray;
    std::vector<std::string> adapterRCArray;
    // シード長 k(fixP: 可変)。-m と -n から「無損失で使える最大の k」を起動時に決める。
    //   k = min( kSeedMax, min_{adapter, x∈[m,L]} floor(x / (allow(x)+1)) )
    //   k < kSeedMin ならシードゲート・統合エンジンを使わない(フィルターが効かず表引きが無駄になるため)
#ifndef TRIMTSO_SEED_KMAX
#define TRIMTSO_SEED_KMAX 10      // 表サイズ 4^k×8B/アダプター(k=10 で 8MB)。11 以上はメモリ過大
#endif
#ifndef TRIMTSO_SEED_KMIN
#define TRIMTSO_SEED_KMIN 6
#endif
    static constexpr int kSeedMax = TRIMTSO_SEED_KMAX;
    static constexpr int kSeedMin = TRIMTSO_SEED_KMIN;
    int kSeed = kSeedMax;
    struct SeedLoc { uint32_t code; uint16_t pos; };
    std::vector<std::vector<SeedLoc>> seedIndex;
    // k-mer 索引(全アダプター共通の CSR): コード c のエントリは kHits[kOff[c] .. kOff[c+1])、
    //   各エントリ = (アダプター番号, そのアダプター内の出現位置ビット集合)。アダプター番号の昇順。
    //   旧版の「アダプターごとに 4^k 要素の密な表(k=10 で 8MB/本)」と同じ情報を 4^k+1 個の uint32 だけで持つ。
    struct KHit { uint32_t ai; uint64_t pos; };
    std::vector<uint32_t> kOff;
    std::vector<KHit> kHits;
    inline uint64_t seedPos(size_t ai, uint32_t code) const {      // 旧 seedLookup[ai][code]
        for (uint32_t z = kOff[code], ze = kOff[code + 1]; z < ze; ++z)
            if (kHits[z].ai == ai) return kHits[z].pos;
        return 0;
    }
    std::vector<bool> seedUsable;
    bool seedKUsable = true;      // kSeed >= kSeedMin
    // 末端パス(side0/side1)の無損失シードゲートが使えるか(アダプターごと)。
    std::vector<bool> endGateUsable;
    // ── アダプター間の共有(fixL) ──
    // 統合ゲート: kOff/kHits を1回走査して全アダプターの判定をビット集合(gateWords 語、本数上限なし)で返す
    bool unionGateOK = false;
    size_t gateWords = 1;
    // スライスID: 内容が同じスライス(adapter[ap, ap+x))は同じID。
    //   sliceId0[a][x] = adapter[L-x, L) (side0), sliceId1[a][x] = adapter[0, x) (side1)
    std::vector<std::vector<int>> sliceId0, sliceId1;
    int nSliceIds = 0;
    // superOf[b] = b を部分文字列として含む別アダプター a の一覧(-p 候補集合の包含関係)
    std::vector<std::vector<int>> superOf;
    // ── 統合エンジンのアダプター間共有(fixO) ──
    // rootOf[b]: b を部分文字列として含む最長のアダプター(同長なら番号が小さい方。含むものが無ければ b 自身)
    // rootShift[b]: root 内での b の開始位置 s (b = root[s, s+Lb))
    //   b の (off, y) スライス b[y, y+x) は root の (off, y+s) スライスと同一内容
    //   → シード走査・照合(DP/閉形式)は root で1回だけ行い、b は結果を読むだけ
    // rootSlot[r]: root ごとの作業領域番号(root でなければ -1)
    std::vector<int> rootOf, rootShift, rootSlot;
    int nRoots = 0;
    int matchLength;
    double maxMismatchValue;   // -n: >=1=許容ミスマッチ数 / <1=窓長に対する割合(floor(窓長*-n))
    int maxIndels;
    bool recurse;
    bool partial;
    bool internalEnable;
    double seedRatio;
    int seedFloor;
    int maxInwardOffset;   // 末端照合の内側オフセット上限(-K、既定0=従来どおり)
    long long internalTrimCount = 0;
    static constexpr int kKeepFlank = 20;
    mutable std::mutex statsMutex;

    std::string reverseComplement(const std::string& seq) {
        std::string rc = seq;
        std::reverse(rc.begin(), rc.end());
        for (char& c : rc) {
            c = toupper(c);
            switch (c) {
                case 'A': c = 'T'; break;
                case 'T': c = 'A'; break;
                case 'U': c = 'A'; break;
                case 'C': c = 'G'; break;
                case 'G': c = 'C'; break;
                case 'R': c = 'Y'; break;
                case 'Y': c = 'R'; break;
                case 'K': c = 'M'; break;
                case 'M': c = 'K'; break;
                case 'S': c = 'S'; break;
                case 'W': c = 'W'; break;
                case 'B': c = 'V'; break;
                case 'D': c = 'H'; break;
                case 'H': c = 'D'; break;
                case 'V': c = 'B'; break;
                case 'N': c = 'N'; break;
                default: c = 'N'; break;
            }
        }
        return rc;
    }

    // ── IUPAC一致判定: 256x256 テーブル参照 (旧実装 iupacMatchSlow と完全同一の真理値) ──
    // 旧版は呼び出しごとに toupper×2 + switch を行っており、照合ループの主要コストだった。
    static bool iupacMatchSlow(char readBase, char adapterBase) {
        readBase = toupper(static_cast<unsigned char>(readBase));
        adapterBase = toupper(static_cast<unsigned char>(adapterBase));
        if (readBase == adapterBase) return true;
        if (adapterBase == 'N') return true;
        switch (adapterBase) {
            case 'R': return (readBase == 'A' || readBase == 'G');
            case 'Y': return (readBase == 'C' || readBase == 'T');
            case 'S': return (readBase == 'G' || readBase == 'C');
            case 'W': return (readBase == 'A' || readBase == 'T');
            case 'K': return (readBase == 'G' || readBase == 'T');
            case 'M': return (readBase == 'A' || readBase == 'C');
            case 'B': return (readBase != 'A');
            case 'D': return (readBase != 'C');
            case 'H': return (readBase != 'G');
            case 'V': return (readBase != 'T');
            default: return false;
        }
    }
    struct IupacTable {
        uint8_t t[256][256];   // t[adapter][read]
        IupacTable() {
            for (int a = 0; a < 256; ++a)
                for (int r = 0; r < 256; ++r)
                    t[a][r] = iupacMatchSlow(static_cast<char>(r), static_cast<char>(a)) ? 1 : 0;
        }
    };
    static const IupacTable& iupacTable() { static const IupacTable tbl; return tbl; }
    const IupacTable& iupac_ = iupacTable();
    inline bool isIUPACMatch(char readBase, char adapterBase) const {
        return iupac_.t[static_cast<unsigned char>(adapterBase)][static_cast<unsigned char>(readBase)];
    }
    int calculateBaseDistance(char base1, char base2) {
        return isIUPACMatch(base1, base2) ? 0 : 1;
    }

    // ── 末端照合: adapter[ap, ap+x) と read[sp, ...) の照合 ──
    // -D 0 (既定): 長さxの位置対応(ハミング)。消費read長 j = x。従来と同一。
    // -D N (N>=1): 置換+挿入+欠失を1エラーとして数える帯域付き整列。indelはN個まで。
    //   ・整列の両端は一致塩基に固定(端のindelは別の x/off 候補と重複するため)
    //   ・総エラー(置換+indel) <= allowedMismatches(x) を満たす j のうち、
    //     総エラー最少の j を採用し、同数なら最長の j を採用
    //     (エラー0で一致するなら余計なindelを使わない=インサート先頭Gを削らない)
    // 戻り値: 消費read長 j (0=不一致)。cost に総エラー数を返す。
    int alignSlice(const std::string& a, size_t ap, int x,
                   const std::string& seq, size_t sp, int allow, int& cost) {
        const size_t avail = seq.size() > sp ? seq.size() - sp : 0;
        cost = 0;
        if (maxIndels <= 0) {
            if (avail < (size_t)x) return 0;
            int mm = 0;
            for (int i = 0; i < x; ++i) {
                if (!isIUPACMatch(seq[sp + i], a[ap + i]) && ++mm > allow) return 0;
            }
            cost = mm;
            return x;
        }
        // 高速経路1: 先頭一致固定 → DP確保より前に判定(旧版は確保後に判定していた)
        if (avail == 0 || !isIUPACMatch(seq[sp], a[ap])) return 0;
        // 高速経路2: allow==0 ならコスト0経路=indelなし・置換なし(indelも1エラー)。
        //   DPでも v+d>0 の状態は全て枝刈りされ、到達可能な終端は j=x のみ → ハミング完全一致と同値。
        if (allow == 0) {
            if (avail < (size_t)x) return 0;
            for (int i = 1; i < x; ++i)
                if (!isIUPACMatch(seq[sp + i], a[ap + i])) return 0;
            cost = 0;
            return x;
        }
#ifndef TRIMTSO_NO_FAST1
        // 高速経路3: allow==1 (既定 -n 0.05 なら x=20..39) は閉形式で厳密に解く。
        //   1エラーの経路は「挿入1(j=x+1)」「置換1(j=x)」「欠失1(j=x-1)」のみで、
        //   DPの規則(先頭・終端一致固定、エラー最少→最長j)をそのまま再現する。
        //   P  = 対角0の先頭一致長
        //   s0 = 対角0、s1 = read側+1ずれ、sm = read側-1ずれ の末尾一致長
        if (allow == 1 && x >= 3) {
            const int lim0 = (int)std::min<size_t>(avail, (size_t)x);
            int P = 0;
            while (P < lim0 && isIUPACMatch(seq[sp + P], a[ap + P])) ++P;
            if (P == x) { cost = 0; return x; }                       // 完全一致
            cost = 1;
            // 挿入: read[0,k)=a[0,k), read[k+1,x+1)=a[k,x), 1<=k<=x-1
            if (avail >= (size_t)x + 1) {
                int s1 = 0;
                while (s1 < x && isIUPACMatch(seq[sp + x - s1], a[ap + x - 1 - s1])) ++s1;
                if (std::max(1, x - s1) <= std::min(P, x - 1)) return x + 1;
            }
            // 置換: 不一致位置 m (1<=m<=x-2)、read[0,m)=a[0,m), read[m+1,x)=a[m+1,x)
            if (avail >= (size_t)x) {
                int s0 = 0;
                while (s0 < x && isIUPACMatch(seq[sp + x - 1 - s0], a[ap + x - 1 - s0])) ++s0;
                if (std::max(1, x - 1 - s0) <= std::min(P, x - 2)) return x;
            }
            // 欠失: adapter[i] を飛ばす (1<=i<=x-2)、read[0,i)=a[0,i), read[i,x-1)=a[i+1,x)
            if (avail >= (size_t)x - 1) {
                int sm = 0;
                while (sm < x - 1 && isIUPACMatch(seq[sp + x - 2 - sm], a[ap + x - 1 - sm])) ++sm;
                if (std::max(1, x - 1 - sm) <= std::min(P, x - 2)) return x - 1;
            }
            cost = 0;
            return 0;
        }
#endif
        const int D = maxIndels;
        const int W = 2 * D + 1;                       // j - i ∈ [-D, D]
        const int INF = 1 << 28;
        // dp[(d*(x+1) + i)*W + (j-i+D)] = 置換数 (d = indel数)
        // 旧版: thread_local vector の assign(毎回 fill + 解放判定)。x<=64, D<=3 はスタック配列で足りる。
        const size_t need = (size_t)(D + 1) * (x + 1) * W;
        int stackDp[4 * 65 * 7];
        thread_local std::vector<int> heapDp;
        int* dp;
        if (need <= sizeof(stackDp) / sizeof(int)) dp = stackDp;
        else { heapDp.resize(need); dp = heapDp.data(); }
        std::fill_n(dp, need, INF);
        auto at = [&](int d, int i, int j) -> int& { return dp[((size_t)d * (x + 1) + i) * W + (j - i + D)]; };
        at(0, 1, 1) = 0;
        for (int i = 1; i < x; ++i) {                   // 最終塩基(x-1)は終端一致で別処理
            bool alive = false;
            for (int dj = -D; dj <= D; ++dj) {
                const int j = i + dj;
                if (j < 1 || (size_t)j > avail) continue;
                for (int d = 0; d <= D; ++d) {
                    const int v = at(d, i, j);
                    if (v >= INF || v + d > allow) continue;
                    alive = true;
                    // 対角(一致/置換)
                    if (i + 1 < x && (size_t)j < avail) {
                        int nv = v + (isIUPACMatch(seq[sp + j], a[ap + i]) ? 0 : 1);
                        int& t = at(d, i + 1, j + 1);
                        if (nv < t) t = nv;
                    }
                    if (d < D) {
                        // adapter塩基の欠失(readに無い)
                        if (i + 1 < x && dj - 1 >= -D) {
                            int& t = at(d + 1, i + 1, j);
                            if (v < t) t = v;
                        }
                        // readへの挿入
                        if (dj + 1 <= D && (size_t)(j + 1) <= avail) {
                            int& t = at(d + 1, i, j + 1);
                            if (v < t) t = v;
                        }
                    }
                }
            }
            if (!alive) return 0;                        // 早期打ち切り
        }
        // 終端: adapter[x-1] と read[j-1] の一致を要求。
        // 総エラー最少の j を採用し、同数なら最長の j(長い側から走査して < で更新)。
        if (x == 1) { cost = 0; return 1; }
        int bestJ = 0, bestCost = INF;
        for (int j = std::min<int>(x + D, (int)avail); j >= std::max(2, x - D); --j) {
            const int i = x - 1, jp = j - 1;
            if (jp - i < -D || jp - i > D) continue;
            if (!isIUPACMatch(seq[sp + jp], a[ap + x - 1])) continue;
            int c = INF;
            for (int d = 0; d <= D; ++d) {
                const int v = at(d, i, jp);
                if (v < INF && v + d < c) c = v + d;
            }
            if (c <= allow && c < bestCost) { bestCost = c; bestJ = j; }
        }
        if (bestJ) cost = bestCost;
        return bestJ;
    }

    // ── side1 一括照合: adapter[0,x) を全 x (1..L) について1回のDPで評価 ──
    // outJ[x], outC[x] は alignSlice(a, 0, x, seq, sp, allowedMismatches(x), c) と同一。
    //   ・ap=0 固定なので、DPの行 i (adapter[0,i) 消費済み) の値は x >= i+1 の全 x で共通
    //     (行 i への遷移は 行i-1 からの対角/欠失 と 行i 内の挿入のみで、x に依存しない)
    //   ・枝刈りは allow(L) (= 全 x の最大許容、allow は x に単調非減少) で行う。
    //     エラーは経路に沿って単調増加なので、x ごとの最終判定 c <= allow(x) で同一結果になる
    //   ・終端評価(x = i+1)は 行 i の挿入遷移まで終えてから行う(alignSlice と同じ順序)
    void prefixAllSlices(const std::string& a, const std::string& seq, size_t sp,
                         std::vector<int>& outJ, std::vector<int>& outC) {
        const int L = (int)a.size();
        outJ.assign(L + 1, 0); outC.assign(L + 1, 0);
        const size_t avail = seq.size() > sp ? seq.size() - sp : 0;
        if (maxIndels <= 0) {                               // -D 0: ハミング(端固定なし)
            int mm = 0;
            for (int x = 1; x <= L && (size_t)x <= avail; ++x) {
                if (!isIUPACMatch(seq[sp + x - 1], a[x - 1])) ++mm;
                if (mm <= allowedMismatches(x)) { outJ[x] = x; outC[x] = mm; }
            }
            return;
        }
        if (avail == 0 || !isIUPACMatch(seq[sp], a[0])) return;   // 先頭一致固定(全 x 共通)
        outJ[1] = 1;                                        // x==1 は alignSlice でも 1 を返す
        if (L < 2) return;
        const int D = maxIndels, W = 2 * D + 1, INF = 1 << 28;
        const int maxAllow = allowedMismatches(L);
        const size_t need = (size_t)(D + 1) * (L + 1) * W;
        int stackDp[4 * 65 * 7];
        thread_local std::vector<int> heapDp;
        int* dp;
        if (need <= sizeof(stackDp) / sizeof(int)) dp = stackDp;
        else { heapDp.resize(need); dp = heapDp.data(); }
        std::fill_n(dp, need, INF);
        auto at = [&](int d, int i, int j) -> int& { return dp[((size_t)d * (L + 1) + i) * W + (j - i + D)]; };
        at(0, 1, 1) = 0;
        for (int i = 1; i < L; ++i) {
            bool alive = false;
            for (int dj = -D; dj <= D; ++dj) {
                const int j = i + dj;
                if (j < 1 || (size_t)j > avail) continue;
                for (int d = 0; d <= D; ++d) {
                    const int v = at(d, i, j);
                    if (v >= INF || v + d > maxAllow) continue;
                    alive = true;
                    if (i + 1 < L && (size_t)j < avail) {
                        int nv = v + (isIUPACMatch(seq[sp + j], a[i]) ? 0 : 1);
                        int& t = at(d, i + 1, j + 1); if (nv < t) t = nv;
                    }
                    if (d < D) {
                        if (i + 1 < L && dj - 1 >= -D) { int& t = at(d + 1, i + 1, j); if (v < t) t = v; }
                        if (dj + 1 <= D && (size_t)(j + 1) <= avail) { int& t = at(d + 1, i, j + 1); if (v < t) t = v; }
                    }
                }
            }
            if (!alive) return;                             // 以降の全 x は不一致
            // 行 i 完成 → x = i+1 の終端評価
            const int x = i + 1, allow = allowedMismatches(x);
            int bestJ = 0, bestCost = INF;
            for (int j = std::min<int>(x + D, (int)avail); j >= std::max(2, x - D); --j) {
                const int jp = j - 1;
                if (jp - i < -D || jp - i > D) continue;
                if (!isIUPACMatch(seq[sp + jp], a[x - 1])) continue;
                int c = INF;
                for (int d = 0; d <= D; ++d) { const int v = at(d, i, jp); if (v < INF && v + d < c) c = v + d; }
                if (c <= allow && c < bestCost) { bestCost = c; bestJ = j; }
            }
            if (bestJ) { outJ[x] = bestJ; outC[x] = bestCost; }
        }
    }

    // ── 統合エンジン(fixN)の (y, 全x) 一括照合 ──
    // adapter[y, y+x) と read[sp, ...) を x = 1..Xmax (Xmax = L-y) について一度に照合する。
    //   post[x]: 行 x-1 の挿入遷移を含めた終端評価 = alignSlice(a, y, x, ...) と同一(メイン用)
    //   pre[x] : 行 x-1 の挿入遷移を含めない終端評価 = 従来 -p エンジンと同一(-p 用)
    // J=0 は不一致。D>=1 前提(D=0 は呼び出し側で累積ハミング)。
    // allow(Xmax) <= 1 なら閉形式(各対角の一致連長を漸化式で求め O(Xmax))、それ以外は帯域DP。
    void sliceAll(const std::string& a, int y, const std::string& seq, size_t sp, int avail, int Xmax,
                  bool wantPre, int* postJ, int* postC, int* preJ, int* preC, bool forceDP = false) {
        for (int x = 0; x <= Xmax; ++x) { postJ[x] = 0; postC[x] = 0; preJ[x] = 0; preC[x] = 0; }
        if (avail <= 0 || !isIUPACMatch(seq[sp], a[y])) return;      // 先頭一致固定
        const int D = maxIndels;
        if (!forceDP && allowedMismatches(Xmax) <= 1) {
            // 一致連長(アダプター位置 q を終端とする): R0 対角0, R1 read=q+1, Rm read=q-1
            int Pfull = 0;
            { const int lim = std::min(avail, Xmax); while (Pfull < lim && isIUPACMatch(seq[sp + Pfull], a[y + Pfull])) ++Pfull; }
            int r0 = 0, r1 = 0, rm = 0;
            for (int q = 0; q < Xmax; ++q) {
                r0 = (q < avail && isIUPACMatch(seq[sp + q], a[y + q])) ? r0 + 1 : 0;
                r1 = (q + 1 < avail && isIUPACMatch(seq[sp + q + 1], a[y + q])) ? r1 + 1 : 0;
                rm = (q >= 1 && q - 1 < avail && isIUPACMatch(seq[sp + q - 1], a[y + q])) ? rm + 1 : 0;
                const int x = q + 1;
                if (x < 3) {                                   // x<3 は閉形式の対象外 → 完全一致のみ評価
                    if (Pfull >= x && avail >= x) { postJ[x] = preJ[x] = x; }
                    continue;
                }
                const int P = std::min(Pfull, x);
                if (P == x) { postJ[x] = x; preJ[x] = x; continue; }        // 完全一致(cost 0)
                if (allowedMismatches(x) < 1) continue;
                const int s1 = std::min(r1, x), s0 = std::min(r0, x), sm = std::min(rm, x - 1);
                const bool insOK  = avail >= x + 1 && std::max(1, x - s1) <= std::min(P, x - 1);
                const bool insPre = avail >= x + 1 && std::max(1, x - s1) <= std::min(P, x - 2);  // 行x-1の挿入を除外
                const bool subOK  = avail >= x     && std::max(1, x - 1 - s0) <= std::min(P, x - 2);
                const bool delOK  = avail >= x - 1 && std::max(1, x - 1 - sm) <= std::min(P, x - 2);
                (void)D;
                if (insOK) { postJ[x] = x + 1; postC[x] = 1; }
                else if (subOK) { postJ[x] = x; postC[x] = 1; }
                else if (delOK) { postJ[x] = x - 1; postC[x] = 1; }
                if (wantPre) {
                    if (insPre) { preJ[x] = x + 1; preC[x] = 1; }
                    else if (subOK) { preJ[x] = x; preC[x] = 1; }
                    else if (delOK) { preJ[x] = x - 1; preC[x] = 1; }
                }
            }
            return;
        }
        // 帯域DP(従来 -p エンジンと同じ遷移。終端評価を挿入遷移の前後で2回)
        const int INF = 1 << 28, W = 2 * D + 1;
        const int maxJ = std::min(avail, Xmax + D);
        const size_t stride = static_cast<size_t>(Xmax + 1) * W;
        const size_t need = static_cast<size_t>(D + 1) * stride;
        int stackDp[4 * 65 * 7];
        thread_local std::vector<int> heapDp;
        int* dp;
        if (need <= sizeof(stackDp) / sizeof(int)) dp = stackDp;
        else { heapDp.resize(need); dp = heapDp.data(); }
        std::fill_n(dp, need, INF);
        auto at = [&](int d, int i, int j) -> int& {
            return dp[static_cast<size_t>(d) * stride + static_cast<size_t>(i) * W + (j - i + D)];
        };
        auto term = [&](int i, int x, int& bc) -> int {
            const int allow = allowedMismatches(x);
            int bx = 0; bc = INF;
            for (int j = std::min(maxJ, x + D); j >= std::max(2, x - D); --j) {
                const int jp = j - 1;
                if (jp - i < -D || jp - i > D) continue;
                if (!isIUPACMatch(seq[sp + jp], a[y + x - 1])) continue;
                int c = INF;
                for (int d = 0; d <= D; ++d) { const int v = at(d, i, jp); if (v < INF && v + d < c) c = v + d; }
                if (c <= allow && c < bc) { bc = c; bx = j; }
            }
            return bx;
        };
        postJ[1] = preJ[1] = 1;
        at(0, 1, 1) = 0;
        const int maxAllow = allowedMismatches(Xmax);
        for (int i = 1; i < Xmax; ++i) {
            const int x = i + 1;
            if (wantPre) { int bc; const int bx = term(i, x, bc); if (bx) { preJ[x] = bx; preC[x] = bc; } }
            bool alive = false;
            for (int dj = -D; dj <= D; ++dj) {
                const int j = i + dj;
                if (j < 1 || j > maxJ) continue;
                for (int d = 0; d <= D; ++d) {
                    const int v = at(d, i, j);
                    if (v >= INF || v + d > maxAllow) continue;
                    alive = true;
                    if (i + 1 < Xmax && j < maxJ) {
                        const int nv = v + (isIUPACMatch(seq[sp + j], a[y + i]) ? 0 : 1);
                        int& z = at(d, i + 1, j + 1); if (nv < z) z = nv;
                    }
                    if (d < D) {
                        if (i + 1 < Xmax && dj - 1 >= -D) { int& z = at(d + 1, i + 1, j); if (v < z) z = v; }
                        if (dj + 1 <= D && j + 1 <= maxJ) { int& z = at(d + 1, i, j + 1); if (v < z) z = v; }
                    }
                }
            }
            if (!alive) return;
            { int bc; const int bx = term(i, x, bc); if (bx) { postJ[x] = bx; postC[x] = bc; } }
        }
    }

    // 許容ミスマッチ数: -n>=1=数, -n<1=窓長に対する割合(floor(窓長*-n))
    int allowedMismatches(int winlen) const {
        return maxMismatchValue < 1.0
            ? (int)(maxMismatchValue * (double)winlen)
            : (int)maxMismatchValue;
    }

    // 内部TSO走査: 全リード長を走査し、アダプタ(A)とそのRC両方の完全一致シードで
    // 内部断片を検出する。プライマー性質に基づく配向別規則:
    //   fwd断片 = 挿入は断片の3'側 → 断片右端eで5'側を一括破棄(3'フランク保持)
    //   RC断片  = 挿入は断片の5'側 → 断片左端sで3'側を一括破棄(5'フランク保持)
    // シード長=clamp(round(seedRatio*アダプタ長), seedFloor, アダプタ長)。
    // アダプタ長<seedFloorのときは全長一致(-n許容)で検出(mmCap延長なし)。
    // 保持フランク<kKeepFlankの発火は触らない(端パスの担当)。
    // 戻り値: 切断した断片数(0=検出なし)
    int internalTrim(std::string& seq, std::string& qual, size_t* leftShift = nullptr) {
        if (!internalEnable || seq.length() < 40) return 0;
        int frags = 0;
        while (true) {   // 左から1断片切り→再走査(上限なし)。1切断ごとにリードはseedFloor(≥4)bp以上短くなるので必ず停止
            bool cut = false;
            for (size_t adapterIdx = 0; adapterIdx < adapterArray.size() && !cut; ++adapterIdx) {
                const std::string& A = adapterArray[adapterIdx].sequence;
                const int alen = (int)A.length();
                const bool fullOnly = alen < seedFloor;      // 短アダプタは全長完全一致のみ
                const int seedLen = fullOnly ? alen
                    : std::min(alen, std::max(seedFloor, (int)std::lround(alen * seedRatio)));
                const int mmCap = fullOnly ? 0 : std::max(1, (int)std::lround(alen * 0.1));
                const std::string* refs[2] = { &A, &adapterRCArray[adapterIdx] };   // [0]=fwd, [1]=RC (cached)
                for (int o = 0; o < 2 && !cut; ++o) {
                    const std::string& ref = *refs[o];
                    for (int i = 0; i + seedLen <= alen && !cut; ++i) {   // fullOnlyなら1窓(=全長)
                        // 案B: シード窓ごとにミスマッチ数を数える走査。許容=-n(>=1=数/<1=窓長割合)。
                        // 全長一致経路(短アダプタ)も -n 許容。許容内の窓はミスマッチ最少優先・
                        // 同数は最左の順に試す。
                        const int allow = allowedMismatches(seedLen);
                        const int nWin = (int)seq.length() - seedLen + 1;
                        std::vector<std::pair<int,int>> cand;   // (p, seedMm)
                        for (int mm0 = 0; mm0 <= allow; ++mm0) {
                            for (int p = 0; p < nWin; ++p) {
                                int mmw = 0;
                                for (int k = 0; k < seedLen; ++k) {
                                    if (seq[p + k] != ref[i + k]) {
                                        ++mmw;
                                        if (allow < mmw) break;
                                    }
                                }
                                if (mmw == mm0) cand.emplace_back(p, mm0);
                            }
                        }
                        for (size_t ci = 0; ci < cand.size() && !cut; ++ci) {
                            const size_t p = (size_t)cand[ci].first;
                            // T8b(an1): the mismatch that trips the stop is never
                            // consumed. Extension budget shrinks by the seed mm so the
                            // total mm (seed + extension, trip counted) stays within
                            // (-n value) + mmCap.
                            const int extCap = std::max(0, mmCap - cand[ci].second);
                            if (o == 0) {
                                // fwd: 右端eまで延長(mmCap、fullOnly=0mm) → [0:e)破棄、[e:]保持
                                int mm = 0; size_t e = p + seedLen; int ai = i + seedLen;
                                while (e < seq.length() && ai < alen) {
                                    if (calculateBaseDistance(seq[e], ref[ai]) == 0) { ++e; ++ai; continue; }
                                    if (++mm > extCap) break;
                                    ++e; ++ai;
                                }
                                if (seq.length() - e >= kKeepFlank) {        // 3'フランク最低長
                                    seq = seq.substr(e); qual = qual.substr(e);
                                    if (leftShift) *leftShift += e;
                                    cut = true; ++frags;
                                }
                            } else {
                                // RC: 左端sまで延長(mmCap、fullOnly=0mm) → [s:]破棄、[:s]保持
                                int mm = 0; size_t s = p; int ai = i;
                                while (s > 0 && ai > 0) {
                                    if (calculateBaseDistance(seq[s - 1], ref[ai - 1]) == 0) { --s; --ai; continue; }
                                    if (++mm > extCap) break;
                                    --s; --ai;
                                }
                                if (s >= kKeepFlank) {                       // 5'フランク最低長
                                    seq = seq.substr(0, s); qual = qual.substr(0, s);
                                    cut = true; ++frags;
                                }
                            }
                        }
                    }
                }
            }
            if (!cut) break;
        }
        return frags;
    }

public:
    static int base2(char c) {
        switch (std::toupper(static_cast<unsigned char>(c))) {
            case 'A': return 0; case 'C': return 1; case 'G': return 2; case 'T': return 3;
            default: return -1;
        }
    }
    bool encode10(const std::string& str, size_t p, uint32_t& code) const {   // 名前は互換のため(長さは kSeed)
        if (p + kSeed > str.size()) return false;
        uint32_t v=0;
        for(int i=0;i<kSeed;++i){int b=base2(str[p+i]);if(b<0)return false;v=(v<<2)|static_cast<uint32_t>(b);}
        code=v; return true;
    }

    AdapterTrimmer(const std::vector<AdapterInfo>& adapterInfos, int matchLen = 8, double maxMismatchVal = 0, int maxIndelsArg = 0, bool rc = false, bool p = false,
                   bool internalEn = false, double seedR = 0.7, int seedF = 18, int maxInOff = 0)
        : adapterArray(adapterInfos), matchLength(matchLen), maxMismatchValue(maxMismatchVal), maxIndels(maxIndelsArg), recurse(rc), partial(p),
          internalEnable(internalEn), seedRatio(seedR), seedFloor(seedF), maxInwardOffset(maxInOff) {
        adapterRCArray.reserve(adapterArray.size());
        for (const auto& a : adapterArray) adapterRCArray.push_back(reverseComplement(a.sequence));
        // ── シード長 k の決定(鳩の巣条件を満たす最大値) ──
        {
            int k = kSeedMax;
            bool anyX = false;
            for (const auto& ad : adapterArray) {
                const int L = static_cast<int>(ad.sequence.size());
                for (int x = std::max(1, matchLen); x <= L; ++x) {
                    anyX = true;
                    k = std::min(k, x / (allowedMismatches(x) + 1));
                }
            }
            kSeed = anyX ? k : kSeedMax;
            seedKUsable = anyX && kSeed >= kSeedMin;
            if (kSeed < 1) kSeed = 1;
        }
        seedIndex.resize(adapterArray.size());
        seedUsable.assign(adapterArray.size(), true);
        for(size_t ai=0; ai<adapterArray.size(); ++ai){
            const auto& a=adapterArray[ai].sequence;
            if(!seedKUsable || a.size()<static_cast<size_t>(kSeed) || a.size()>64){seedUsable[ai]=false;continue;}
            for(size_t p0=0;p0+kSeed<=a.size();++p0){
                uint32_t c=0;
                if(!encode10(a,p0,c)){seedUsable[ai]=false;break;}
                seedIndex[ai].push_back({c,static_cast<uint16_t>(p0)});
            }
            if(!seedUsable[ai]) seedIndex[ai].clear();
        }
        // CSR 索引の構築(seedUsable なアダプターのみ。旧 seedLookup と同じ内容)
        {
            std::vector<std::pair<uint32_t, KHit>> tmp;   // (code, hit)
            for (size_t ai = 0; ai < adapterArray.size(); ++ai) {
                if (!seedUsable[ai]) continue;
                std::vector<std::pair<uint32_t, uint64_t>> per;
                for (const auto& sl : seedIndex[ai]) per.emplace_back(sl.code, uint64_t(1) << sl.pos);
                std::sort(per.begin(), per.end());
                for (size_t z = 0; z < per.size();) {
                    uint64_t m = 0; size_t w = z;
                    while (w < per.size() && per[w].first == per[z].first) m |= per[w++].second;
                    tmp.push_back({per[z].first, KHit{static_cast<uint32_t>(ai), m}});
                    z = w;
                }
            }
            std::sort(tmp.begin(), tmp.end(), [](const auto& x, const auto& y) {
                return x.first != y.first ? x.first < y.first : x.second.ai < y.second.ai; });
            const size_t nCode = size_t(1) << (2 * kSeed);
            kOff.assign(nCode + 1, 0);
            for (const auto& t : tmp) ++kOff[t.first + 1];
            for (size_t c = 0; c < nCode; ++c) kOff[c + 1] += kOff[c];
            kHits.resize(tmp.size());
            for (size_t z = 0; z < tmp.size(); ++z) kHits[z] = tmp[z].second;   // tmp は code 順なのでそのまま並ぶ
        }
        // ── 末端パス用 無損失シードゲートの適用条件 ──
        // 鳩の巣原理: 長さ x のアダプタースライスを e = allow(x) 個以下の編集(置換/挿入/欠失)で
        // 照合するとき、スライスを e+1 個の連続断片(各長さ >= floor(x/(e+1)))に分ければ
        // 少なくとも1断片は無編集 = read と完全一致する。floor(x/(e+1)) >= kSeed なら
        // 「アダプター中の10-merがリード照合窓に完全一致で出現」が候補の必要条件になる。
        //   ・全 x ∈ [matchLength, L] で (e+1)*kSeed <= x を要求(e は allow(x))
        //   ・FIX-E rescue (x=L, 置換1) は allow(L)>=1 のときのみ → (1+1)*kSeed <= L も上の条件に含まれる
        //   ・アダプターは ACGT のみ(seedUsable)。read の非ACGT は ACGT アダプターと一致しないので
        //     encode10 で飛ばしても取りこぼしはない
        endGateUsable.assign(adapterArray.size(), false);
        for (size_t ai = 0; ai < adapterArray.size(); ++ai) {
            if (!seedUsable[ai] || matchLength < kSeed) continue;
            const int L = static_cast<int>(adapterArray[ai].sequence.size());
            bool ok = true;
            for (int x = matchLength; x <= L && ok; ++x)
                if ((allowedMismatches(x) + 1) * kSeed > x) ok = false;
            endGateUsable[ai] = ok;
        }
        buildSharing();
    }

    void buildSharing() {
        const size_t nA = adapterArray.size();
        // 1) 統合シード表
        gateWords = (nA + 63) / 64;
        unionGateOK = !kHits.empty();      // 本数の上限なし(旧版は uint64 1語のため 64 本まで)
        // 2) スライスID(内容が等しいスライスを同一視)
        std::unordered_map<std::string, int> ids;
        sliceId0.assign(nA, {}); sliceId1.assign(nA, {});
        for (size_t ai = 0; ai < nA; ++ai) {
            const std::string& a = adapterArray[ai].sequence;
            const int L = static_cast<int>(a.size());
            sliceId0[ai].assign(L + 1, -1); sliceId1[ai].assign(L + 1, -1);
            for (int x = 1; x <= L; ++x) {
                auto id0 = ids.emplace(a.substr(L - x, x), static_cast<int>(ids.size())).first->second;
                auto id1 = ids.emplace(a.substr(0, x), static_cast<int>(ids.size())).first->second;
                sliceId0[ai][x] = id0; sliceId1[ai][x] = id1;
            }
        }
        nSliceIds = static_cast<int>(ids.size());
        // 2b) 統合エンジン用 root(endGateUsable なアダプター間のみ)
        rootOf.assign(nA, -1); rootShift.assign(nA, 0); rootSlot.assign(nA, -1); nRoots = 0;
        for (size_t b = 0; b < nA; ++b) {
            if (!endGateUsable[b]) continue;
            int best = static_cast<int>(b); size_t bestPos = 0;
            for (size_t a = 0; a < nA; ++a) {
                if (!endGateUsable[a]) continue;
                const size_t pos = adapterArray[a].sequence.find(adapterArray[b].sequence);
                if (pos == std::string::npos) continue;
                const size_t la = adapterArray[a].sequence.size(), lb = adapterArray[best].sequence.size();
                if (la > lb || (la == lb && static_cast<int>(a) < best)) { best = static_cast<int>(a); bestPos = pos; }
            }
            rootOf[b] = best; rootShift[b] = static_cast<int>(bestPos);
        }
        for (size_t b = 0; b < nA; ++b)
            if (rootOf[b] == static_cast<int>(b)) rootSlot[b] = nRoots++;
        // 3) 部分文字列関係
        superOf.assign(nA, {});
        for (size_t b = 0; b < nA; ++b)
            for (size_t a = 0; a < nA; ++a)
                if (a != b && adapterArray[a].sequence.size() >= adapterArray[b].sequence.size()
                    && adapterArray[a].sequence.find(adapterArray[b].sequence) != std::string::npos)
                    superOf[b].push_back(static_cast<int>(a));
    }

    // 統合ゲート: 1回の走査で全アダプターの「照合窓 [left, left+K+L+D) に10-mer完全一致あり」を判定。
    // 各アダプターのビットは endGateHit(ai, seq, left) と同値(seedUsable なアダプターのみ有効)。
    // out は gateWords 語。
    void unionGateMask(const std::string& seq, size_t left, uint64_t* out) const {
        std::fill_n(out, gateWords, 0);
        const size_t rem = seq.size() - left;
        const size_t D = static_cast<size_t>(std::max(0, maxIndels));
        size_t maxWin = 0;
        for (size_t ai = 0; ai < adapterArray.size(); ++ai)
            maxWin = std::max(maxWin, static_cast<size_t>(maxInwardOffset) + adapterArray[ai].sequence.size() + D);
        const size_t win = std::min(rem, maxWin);
        if (win < static_cast<size_t>(kSeed)) return;
        uint32_t code = 0; int run = 0;
        const uint32_t mask = (1u << (2 * kSeed)) - 1;
        for (size_t r = 0; r < win; ++r) {
            const int b = base2(seq[left + r]);
            if (b < 0) { run = 0; code = 0; continue; }
            code = ((code << 2) | static_cast<uint32_t>(b)) & mask;
            if (++run < kSeed) continue;
            for (uint32_t z = kOff[code], ze = kOff[code + 1]; z < ze; ++z) {   // この k-mer の終端 r+1 がそのアダプターの窓内か
                const uint32_t ai = kHits[z].ai;
                uint64_t& w = out[ai >> 6];
                const uint64_t bit = uint64_t(1) << (ai & 63);
                if (w & bit) continue;
                const size_t wa = std::min(rem, static_cast<size_t>(maxInwardOffset) + adapterArray[ai].sequence.size() + D);
                if (r + 1 <= wa) w |= bit;
            }
        }
    }

    // 照合窓 read[left, left+K+L+D) に、アダプターの10-merが1つでも完全一致で出現するか。
    bool endGateHit(size_t ai, const std::string& seq, size_t left) const {
        const size_t L = adapterArray[ai].sequence.size();
        const size_t win = std::min(seq.size() - left,
                                    static_cast<size_t>(maxInwardOffset) + L + static_cast<size_t>(std::max(0, maxIndels)));
        if (win < static_cast<size_t>(kSeed)) return false;
        // ローリング2bit符号化(非ACGTで連続長をリセット)
        uint32_t code = 0; int run = 0;
        const uint32_t mask = (1u << (2 * kSeed)) - 1;
        for (size_t r = 0; r < win; ++r) {
            const int b = base2(seq[left + r]);
            if (b < 0) { run = 0; code = 0; continue; }
            code = ((code << 2) | static_cast<uint32_t>(b)) & mask;
            if (++run >= kSeed && seedPos(ai, code)) return true;
        }
        return false;
    }

    std::pair<std::string, std::string> trimAdapters(const std::string& sequence, const std::string& quality) {
        if (sequence.empty() || quality.empty()) return {sequence, quality};
        std::string seq = sequence;
        std::string qual = quality;
        if (internalTrim(seq, qual) > 0) {           // 先に内部断片を配向別に破棄
            std::lock_guard<std::mutex> lock(statsMutex);
            internalTrimCount++;                      // Step 4のカウンタ
        }
        TrimmedRead forwardTrimmed = forwardTrim(seq, qual);
        std::string rcSequence = reverseComplement(forwardTrimmed.sequence);
        std::string rcQuality = reverseString(forwardTrimmed.quality);
        TrimmedRead rcTrimmed = forwardTrim(rcSequence, rcQuality);
        if (forwardTrimmed.trimmedAdapterIndex != -1) {
            std::lock_guard<std::mutex> lock(statsMutex);
            adapterArray[forwardTrimmed.trimmedAdapterIndex].trimCount++;
        } else if (rcTrimmed.trimmedAdapterIndex != -1) {
            std::lock_guard<std::mutex> lock(statsMutex);
            adapterArray[rcTrimmed.trimmedAdapterIndex].trimCount++;
        }
        std::string finalSequence = reverseComplement(rcTrimmed.sequence);
        std::string finalQuality = reverseString(rcTrimmed.quality);
        return {finalSequence, finalQuality};
    }

    // -J パス1: trimAdapters と同一の切断を行い、切断位置(RecState)を返し、境界を学習する
    void trimAdaptersJ(const std::string& sequence, const std::string& quality,
                       RecState& st, JLearnMap& learn, int jk, int ctxMax) {
        st = RecState{};
        st.f = 0;
        if (sequence.empty() || quality.empty()) { st.a = 0; st.b = static_cast<uint32_t>(sequence.size()); return; }
        std::string seq = sequence;
        std::string qual = quality;
        size_t i0 = 0;
        if (internalTrim(seq, qual, &i0) > 0) {
            std::lock_guard<std::mutex> lock(statsMutex);
            internalTrimCount++;
        }
        TrimmedRead forwardTrimmed = forwardTrim(seq, qual);
        std::string rcSequence = reverseComplement(forwardTrimmed.sequence);
        std::string rcQuality = reverseString(forwardTrimmed.quality);
        TrimmedRead rcTrimmed = forwardTrim(rcSequence, rcQuality);
        if (forwardTrimmed.trimmedAdapterIndex != -1) {
            std::lock_guard<std::mutex> lock(statsMutex);
            adapterArray[forwardTrimmed.trimmedAdapterIndex].trimCount++;
        } else if (rcTrimmed.trimmedAdapterIndex != -1) {
            std::lock_guard<std::mutex> lock(statsMutex);
            adapterArray[rcTrimmed.trimmedAdapterIndex].trimCount++;
        }
        st.a = static_cast<uint32_t>(i0 + forwardTrimmed.cut);
        st.b = st.a + static_cast<uint32_t>(rcTrimmed.sequence.size());
        if (forwardTrimmed.trimmedAdapterIndex != -1) st.f |= 1;
        if (rcTrimmed.trimmedAdapterIndex != -1) st.f |= 2;
        const size_t finalLen = rcTrimmed.sequence.size();
        if (finalLen < static_cast<size_t>(jk)) return;
        uint64_t key, ctx;
        if (st.f & 1) {   // 5'側: キー = 最終配列先頭 k = forwardTrimmed.sequence[0,k) (最終長>=k なので3'切断の影響なし)
            int len = jPackCtx(seq, forwardTrimmed.cut, ctxMax, ctx);
            if (len > 0 && jEncKey(forwardTrimmed.sequence, 0, jk, key)) jLearnAdd(learn[key], ctx, len);
        }
        if (st.f & 2) {   // 3'側(トリム空間=逆相補)
            int len = jPackCtx(rcSequence, rcTrimmed.cut, ctxMax, ctx);
            if (len > 0 && jEncKey(rcTrimmed.sequence, 0, jk, key)) jLearnAdd(learn[key], ctx, len);
        }
    }

    std::vector<AdapterInfo> getTrimStats() const {
        std::lock_guard<std::mutex> lock(statsMutex);
        return adapterArray;
    }

    long long getInternalTrimCount() const {
        std::lock_guard<std::mutex> lock(statsMutex);
        return internalTrimCount;
    }

    void printTrimStats() const {
        std::lock_guard<std::mutex> lock(statsMutex);
        std::cout << "\n=== Adapter Trimming Statistics ===" << std::endl;
        std::cout << "Adapter Name\tSequence\tTrimmed Reads" << std::endl;
        std::cout << "----------------------------------------" << std::endl;
        size_t totalTrimmed = 0;
        for (const auto& adapter : adapterArray) {
            std::cout << adapter.name << "\t" << adapter.sequence << "\t" << adapter.trimCount << std::endl;
            totalTrimmed += adapter.trimCount;
        }
        std::cout << "----------------------------------------" << std::endl;
        std::cout << "Total trimmed reads: " << totalTrimmed << std::endl;
        if (internalEnable) std::cout << "Internal TSO trims: " << internalTrimCount << std::endl;
    }

    void writeTrimStatsToFile(const std::string& filename) const {
        std::lock_guard<std::mutex> lock(statsMutex);
        std::ofstream outFile(filename);
        if (!outFile.is_open()) {
            std::cerr << "Warning: Could not open statistics file: " << filename << std::endl;
            return;
        }
        outFile << "Adapter_Name\tSequence\tTrimmed_Reads\n";
        size_t totalTrimmed = 0;
        for (const auto& adapter : adapterArray) {
            outFile << adapter.name << "\t" << adapter.sequence << "\t" << adapter.trimCount << "\n";
            totalTrimmed += adapter.trimCount;
        }
        outFile << "Total\tAll_Adapters\t" << totalTrimmed << "\n";
        if (internalEnable) outFile << "Internal_TSO_Trimmed_Fragments\t" << internalTrimCount << "\n";
        outFile.close();
        std::cout << "Trimming statistics written to: " << filename << std::endl;
    }

private:
    // ── 処理順(1サイクル) ──
    //   1) メイン: 全アダプターの side0+side1 候補を同じ left で一括評価し、最良の1つだけ切る
    //   2) メインで切れたら -p はスキップ
    //      メインに候補が無い場合のみ -p: 全アダプターの -p 候補を一括評価し、最良の1つだけ切る
    //   アダプターの並び順は完全同点のときの優先順位にのみ影響する
    //   -r あり: トリムが起きたサイクルの後、次のサイクルへ(トリムが無くなるまで)
    //   -r なし: 1サイクルで終了
    //   -p の連鎖ガード(0エラー または x >= 2*matchLength)は「-p で切った後に次サイクルへ進む条件」として維持
    TrimmedRead forwardTrim(const std::string& sequence, const std::string& quality) {
        size_t left = 0;
        auto remaining = [&]() -> size_t { return sequence.size() - left; };
        int usedAdapterIndex = -1;

        // ── 位置スタンプ: (このリード, left) が同じ間だけ共有キャッシュを有効にする ──
        thread_local uint64_t stampCounter = 0;
        uint64_t posStamp = ++stampCounter;
        size_t stampLeft = left;
        auto curStamp = [&]() -> uint64_t {
            if (left != stampLeft) { stampLeft = left; posStamp = ++stampCounter; }
            return posStamp;
        };
        // 統合ゲート(位置ごとに1回だけ走査)
        uint64_t gateStamp = 0;
        thread_local std::vector<uint64_t> gateBuf;
        if (gateBuf.size() < gateWords) gateBuf.resize(gateWords);
        auto gateHas = [&](size_t ai) -> bool {
            const uint64_t st = curStamp();
            if (gateStamp != st) { unionGateMask(sequence, left, gateBuf.data()); gateStamp = st; }
            return (gateBuf[ai >> 6] >> (ai & 63)) & 1;
        };
        // スライス照合メモ: (sliceId, off) → (j, cost)。同一位置で内容が等しいスライスは1回だけ計算
        const size_t nOff = static_cast<size_t>(maxInwardOffset + 1);
        thread_local std::vector<int> memoJ, memoC;
        thread_local std::vector<uint64_t> memoSt;
        const size_t memoN = static_cast<size_t>(nSliceIds) * nOff;
        if (memoSt.size() < memoN) { memoJ.resize(memoN); memoC.resize(memoN); memoSt.resize(memoN, 0); }
        // -p で「候補なし」だったアダプター(同一位置)
        thread_local std::vector<uint64_t> pNoneSt;
        if (pNoneSt.size() < adapterArray.size()) pNoneSt.resize(adapterArray.size(), 0);

        // 候補選択規則(末端パス・-pパス共通):
        //   score = x - kErrPenalty*cost (照合adapter長 - 4×エラー数 = 一致塩基数 - 3×エラー数)
        //   1) score最大  2) エラー最少  3) off最小  4) 切断長(off+j)最長
        //   → 1エラーを含む延長は「一致4塩基以上」を伴う場合のみ短い完全一致に勝つ
        // xは降順に調べ、x < best score になった時点で以降は勝てないので打ち切る。
        static constexpr int kErrPenalty = 4;
        struct Cand { int score = INT_MIN, off = 0, cut = 0, cost = 0, x = 0, gapRescue = 0; };
        auto better = [](const Cand& a, const Cand& b) {
            if (a.score != b.score) return a.score > b.score;
            if (a.cost != b.cost) return a.cost < b.cost;
            // Equal score/cost between a rescued full-length indel path and any other
            // candidate: prefer the gapless one (does not consume an extra insert base).
            if (a.gapRescue != b.gapRescue) return a.gapRescue < b.gapRescue;
            if (a.off != b.off) return a.off < b.off;
            return a.cut > b.cut;
        };
        // E03 rescue (-D 0 here; -D >= 1 via an explicit gapless candidate in the end pass):
        // only for full-length matches with exactly one internal substitution
        // (>=2 matched bases on both sides), penalize it as 2 bp instead of 4.
        auto candidateScore = [&](const std::string& adapter, size_t ap, size_t sp,
                                  int x, int j, int cost) {
            int penalty = kErrPenalty;
            if (maxIndels == 0 && cost == 1 && j == x && x == static_cast<int>(adapter.length())
                && sp + static_cast<size_t>(x) <= remaining()) {
                int mmPos = -1, nmm = 0;
                for (int q = 0; q < x; ++q) {
                    if (!isIUPACMatch(sequence[left + sp + q], adapter[ap + q])) { mmPos = q; ++nmm; }
                }
                if (nmm == 1 && mmPos >= 2 && mmPos <= x - 3) penalty = 2;
            }
            return x - penalty * cost;
        };

        // ── 末端パス: 1アダプター、side0+side1 同時評価で1回だけ切る。切ったら true ──
        auto endPass = [&](size_t adapterIdx) -> Cand {
            const std::string& adapter = adapterArray[adapterIdx].sequence;
            if (remaining() < static_cast<size_t>(matchLength)) return Cand{};
            // 無損失シードゲート: アダプター10-merが照合窓に無ければ side0/side1 とも候補なし
            if (endGateUsable[adapterIdx]) {
                const bool hit = unionGateOK ? gateHas(adapterIdx)
                                             : endGateHit(adapterIdx, sequence, left);
                if (!hit) return Cand{};
            }
            const uint64_t st = curStamp();
            const int Lcur = static_cast<int>(adapter.length());
            Cand best;
            Cand bestR; bool haveR = false;   // FIX-E: margin-gated gapless full-length rescue
            // side1 (adapter[0,x)) は off ごとに1回のDPで全 x を先に求める
            thread_local std::vector<std::vector<int>> s1J, s1C;
            if (s1J.size() < static_cast<size_t>(maxInwardOffset + 1)) {
                s1J.resize(maxInwardOffset + 1); s1C.resize(maxInwardOffset + 1);
            }
            for (int off = 0; off <= maxInwardOffset; ++off) {
                // 他アダプターで同内容の先頭スライスが計算済みなら再利用(TSO と TSO[0:25] 等)
                bool allCached = true;
                for (int x = std::max(1, matchLength); x <= Lcur && allCached; ++x) {
                    const size_t k = static_cast<size_t>(sliceId1[adapterIdx][x]) * nOff + off;
                    if (memoSt[k] != st) allCached = false;
                }
                auto& J = s1J[off]; auto& C = s1C[off];
                if (allCached) {
                    J.assign(Lcur + 1, 0); C.assign(Lcur + 1, 0);
                    for (int x = std::max(1, matchLength); x <= Lcur; ++x) {
                        const size_t k = static_cast<size_t>(sliceId1[adapterIdx][x]) * nOff + off;
                        J[x] = memoJ[k]; C[x] = memoC[k];
                    }
                } else {
                    prefixAllSlices(adapter, sequence, left + static_cast<size_t>(off), J, C);
                    for (int x = 1; x <= Lcur; ++x) {
                        const size_t k = static_cast<size_t>(sliceId1[adapterIdx][x]) * nOff + off;
                        memoJ[k] = J[x]; memoC[k] = C[x]; memoSt[k] = st;
                    }
                }
            }
            for (int x = static_cast<int>(adapter.length()); x >= matchLength; --x) {
                if (x < best.score) break;
                const int allow = allowedMismatches(x);
                // -K: アダプタをリード末端(off=0)に加え、1〜K塩基内側にずらした位置も照合する。
                for (int off = 0; off <= maxInwardOffset; ++off) {
                    if (remaining() < static_cast<size_t>(off + std::max(1, x - maxIndels))) continue;
                    // 末端側スライス adapter[L-x, L) と 先頭側スライス adapter[0, x)
                    for (int side = 0; side < 2; ++side) {
                        int c = 0;
                        const size_t ap = side == 0 ? adapter.length() - x : 0;
                        int j;
                        if (side == 0) {
                            const size_t k = static_cast<size_t>(sliceId0[adapterIdx][x]) * nOff + off;
                            if (memoSt[k] == st) { j = memoJ[k]; c = memoC[k]; }
                            else {
                                j = alignSlice(adapter, ap, x, sequence, left + static_cast<size_t>(off), allow, c);
                                memoJ[k] = j; memoC[k] = c; memoSt[k] = st;
                            }
                        }
                        else { j = s1J[off][x]; c = s1C[off][x]; }
                        if (j) {
                            int sc = candidateScore(adapter, ap, static_cast<size_t>(off), x, j, c);
                            Cand cand{sc, off, off + j, c, x, (sc == x - 2 && j != x) ? 1 : 0};
                            if (better(cand, best)) best = cand;
                        }
                        // E03 rescue for -D >= 1
                        if (maxIndels >= 1 && x == static_cast<int>(adapter.length()) && allow >= 1) {
                            const size_t sp = static_cast<size_t>(off);
                            if (sp + static_cast<size_t>(x) <= remaining()) {
                                int mmPos = -1, nmm = 0;
                                for (int q = 0; q < x && nmm <= 1; ++q)
                                    if (!isIUPACMatch(sequence[left + sp + q], adapter[ap + q])) { mmPos = q; ++nmm; }
                                if (nmm == 1 && mmPos >= 2 && mmPos <= x - 3) {
                                    Cand rescue{x - 2, off, off + x, 1, x};
                                    if (!haveR || better(rescue, bestR)) { bestR = rescue; haveR = true; }   // FIX-E
                                }
                            }
                        }
                    }
                }
            }
            // FIX-E margin gate
            if (haveR && best.score >= bestR.score - 1 && better(bestR, best)) best = bestR;
            return best;                                   // 切断は呼び出し側(全アダプター比較後)
        };

        // ── -p パス: 1アダプター、1回だけ切る。切ったら true ──
        //    chainOK: 連鎖ガード「0エラー」または「x >= 2*matchLength」を満たしたか
        auto partialPass = [&](size_t adapterIdx) -> Cand {
            const std::string& adapter = adapterArray[adapterIdx].sequence;
            if (remaining() < static_cast<size_t>(matchLength)) return Cand{};
            const uint64_t pst = curStamp();
            // b ⊂ a(部分文字列)なら b の -p 候補集合 ⊂ a の -p 候補集合。
            // 同一位置で a が候補なしだったなら b も候補なし。
            for (int a : superOf[adapterIdx]) if (pNoneSt[a] == pst) { pNoneSt[adapterIdx] = pst; return Cand{}; }
            {
                Cand best;
                // Exact-equivalent batched semi-global engine for -p.
                const int L = static_cast<int>(adapter.length());
                const int maxXGlobal = L - 1; // identical to old -p loop
                const int INF = 1 << 28;
                // Lossless 10-mer gate and seed-to-(off,y) reconstruction.
                thread_local std::vector<uint64_t> activeMask;
                activeMask.assign(static_cast<size_t>(maxInwardOffset+1), 0);
                bool useSeed = seedUsable[adapterIdx] && matchLength>=kSeed && maxIndels<=1
                               && maxMismatchValue < 1.0
                               && allowedMismatches(std::min(19,maxXGlobal)) == 0
                               && allowedMismatches(maxXGlobal)<=1;
                // 統合ゲートで10-merヒットなし → activeMask は全0 = 候補なし
                if (useSeed && unionGateOK && !gateHas(adapterIdx)) {
                    pNoneSt[adapterIdx] = pst; return Cand{};
                }
                if(useSeed){
                    const size_t scanN=std::min(remaining(),static_cast<size_t>(maxInwardOffset+L+maxIndels));
                    for(size_t r=0;r+kSeed<=scanN;++r){
                        uint32_t code=0;if(!encode10(sequence,left+r,code))continue;
                        uint64_t positions=seedPos(adapterIdx,code);
                        while(positions){
                            const int aPos=__builtin_ctzll(positions); positions&=positions-1;
                            for(int off=0;off<=maxInwardOffset;++off){
                                for(int e=-maxIndels;e<=maxIndels;++e){
                                    const int y=aPos-(static_cast<int>(r)-off)+e;
                                    if(y>=0 && y<L){activeMask[static_cast<size_t>(off)] |= uint64_t(1)<<y;}
                                }
                            }
                        }
                    }
                } else {
                    const uint64_t allY = L==64 ? ~uint64_t(0) : ((uint64_t(1)<<L)-1);
                    std::fill(activeMask.begin(),activeMask.end(),allY);
                }
                for (int off = 0; off <= maxInwardOffset; ++off) {
                    if (remaining() <= static_cast<size_t>(off)) continue;
                    const size_t sp = static_cast<size_t>(off);
                    const int avail = static_cast<int>(remaining() - sp);
                    uint64_t yMask=activeMask[static_cast<size_t>(off)];
                    while(yMask){
                        const int y=__builtin_ctzll(yMask); yMask&=yMask-1;
                        const int maxX = std::min(maxXGlobal, L - y);
                        if (maxX < matchLength) continue;
                        if (maxIndels <= 0) {
                            // D=0: all x endpoints share one cumulative Hamming scan.
                            int mm = 0;
                            const int lim = std::min(maxX, avail);
                            for (int x = 1; x <= lim; ++x) {
                                if (!isIUPACMatch(sequence[left + sp + x - 1], adapter[y + x - 1])) ++mm;
                                if (x < matchLength) continue;
                                const int allow = allowedMismatches(x);
                                if (mm > allow) continue;
                                Cand cand{x - kErrPenalty * mm, off, off + x, mm, x};
                                if (better(cand, best)) best = cand;
                            }
                            continue;
                        }
                        // Same endpoint anchoring as alignSlice(): first and last bases must match.
                        if (avail == 0 || !isIUPACMatch(sequence[left + sp], adapter[y])) continue;
                        const int D = maxIndels, W = 2 * D + 1;
                        const int maxJ = std::min(avail, maxX + D);
                        std::array<int, 2 * 64 * 3> fixedDp;
                        thread_local std::vector<int> genericDp;
                        int* dpPtr=nullptr; size_t stride=static_cast<size_t>(maxX+1)*W;
                        const size_t need=static_cast<size_t>(D+1)*stride;
                        if(D==1 && maxX<64){std::fill_n(fixedDp.begin(),need,INF);dpPtr=fixedDp.data();}
                        else {genericDp.assign(need,INF);dpPtr=genericDp.data();}
                        auto at = [&](int d, int i, int j) -> int& {
                            return dpPtr[static_cast<size_t>(d)*stride + static_cast<size_t>(i)*W + (j-i+D)];
                        };
                        at(0, 1, 1) = 0;
                        const int maxAllow = allowedMismatches(maxX);
                        for (int i = 1; i < maxX; ++i) {
                            const int x = i + 1;
                            if (x >= matchLength) {
                                const int allow = allowedMismatches(x);
                                // alignSlice equivalence: minimum cost first, longest j on ties.
                                int bx=0,bc=INF;
                                for(int j=std::min(maxJ,x+D);j>=std::max(2,x-D);--j){
                                    if(!isIUPACMatch(sequence[left + sp+j-1],adapter[y+x-1]))continue;
                                    int jp=j-1;if(jp-i < -D || jp-i > D)continue;int c=INF;
                                    for(int d=0;d<=D;++d){int v=at(d,i,jp);if(v<INF)c=std::min(c,v+d);}
                                    if(c<=allow && c<bc){bc=c;bx=j;}
                                }
                                if(bx){Cand cand{x-kErrPenalty*bc,off,off+bx,bc,x};if(better(cand,best))best=cand;}
                            }
                            // Extend shared DP to adapter prefix i+1.
                            for (int dj = -D; dj <= D; ++dj) {
                                const int j = i + dj;
                                if (j < 1 || j > maxJ) continue;
                                for (int d = 0; d <= D; ++d) {
                                    const int v = at(d, i, j);
                                    if (v >= INF || v + d > maxAllow) continue;
                                    if (i + 1 < maxX && j < maxJ) {
                                        int nv = v + (isIUPACMatch(sequence[left + sp + j], adapter[y + i]) ? 0 : 1);
                                        int& z = at(d, i + 1, j + 1); if (nv < z) z = nv;
                                    }
                                    if (d < D) {
                                        if (i + 1 < maxX && dj - 1 >= -D) { int& z=at(d+1,i+1,j); if(v<z)z=v; }
                                        if (dj + 1 <= D && j + 1 <= maxJ) { int& z=at(d+1,i,j+1); if(v<z)z=v; }
                                    }
                                }
                            }
                        }
                    }
                }
                if (best.cut > 0) return best;
            }
            pNoneSt[adapterIdx] = pst;                   // 同一位置で候補なし
            return Cand{};
        };

        // ── 統合エンジン(fixN): side0 / side1 / -p を同じ k-mer 起点 DP で一括評価 ──
        // 候補はすべて「アダプター開始位置 y・照合長 x・リード開始 off」の (y, x) スライス:
        //   side1 = y == 0 (x = m..L)、side0 = x == L - y、-p = x <= min(L-1, L-y)
        // (off, y) ごとに DP を1回だけ L-y まで伸ばし、各 x の終端で3種を分類する。
        //   ・メイン(side0/side1): 行 i の挿入遷移を終えてから評価 (= alignSlice/prefixAllSlices と同一)
        //   ・-p                : 行 i の挿入遷移の前に評価     (= 従来 -p エンジンと同一)
        // y の候補は 10-mer シードの対角 ±D から復元(無損失: endGateUsable の鳩の巣条件)。
        // -p フラグは -p 候補を集めるかどうかだけを決める(DP・シードはメインと共通)。
        // endGateUsable でないアダプター(IUPAC 等)は従来の endPass / partialPass を使う。
        // ── root の作業領域: 起点集合と (off, y) ごとの照合結果(post/pre の J,C 各66) ──
        const size_t nOffR = static_cast<size_t>(maxInwardOffset + 1);
        constexpr size_t kEnt = 66 * 4;
        thread_local std::vector<uint64_t> rootSt, rootAct;
        thread_local std::vector<int> rootMemo;
        if (rootSt.size() < static_cast<size_t>(nRoots)) rootSt.resize(nRoots, 0);
        if (rootAct.size() < static_cast<size_t>(nRoots) * nOffR) rootAct.resize(static_cast<size_t>(nRoots) * nOffR, 0);
        if (rootMemo.size() < static_cast<size_t>(nRoots) * nOffR * 65 * kEnt)
            rootMemo.resize(static_cast<size_t>(nRoots) * nOffR * 65 * kEnt);
        auto memoEntry = [&](int slot, int off, int y) -> int* {
            return rootMemo.data() + ((static_cast<size_t>(slot) * nOffR + off) * 65 + y) * kEnt;
        };
        auto computeRoot = [&](int r) {
            const int slot = rootSlot[r];
            const uint64_t st = curStamp();
            if (rootSt[slot] == st) return;
            rootSt[slot] = st;
            uint64_t* act = rootAct.data() + static_cast<size_t>(slot) * nOffR;
            std::fill_n(act, nOffR, 0);
            if (remaining() < static_cast<size_t>(matchLength)) return;
            const bool hit = unionGateOK ? gateHas(r) : endGateHit(r, sequence, left);
            if (!hit) return;
            const std::string& adapter = adapterArray[r].sequence;
            const int L = static_cast<int>(adapter.length());
            const int D = std::max(0, maxIndels);
            const int K = maxInwardOffset;
            const int yMax = L - matchLength;
            if (yMax < 0) return;
            const uint64_t yLimit = (yMax >= 63) ? ~uint64_t(0) : ((uint64_t(1) << (yMax + 1)) - 1);
            const size_t scanN = std::min(remaining(), static_cast<size_t>(K + L + D));
            uint32_t code = 0; int run = 0;
            const uint32_t mask = (1u << (2 * kSeed)) - 1;
            for (size_t t = 0; t < scanN; ++t) {
                const int bb = base2(sequence[left + t]);
                if (bb < 0) { run = 0; code = 0; continue; }
                code = ((code << 2) | static_cast<uint32_t>(bb)) & mask;
                if (++run < kSeed) continue;
                uint64_t positions = seedPos(r, code);
                const int rr = static_cast<int>(t) - kSeed + 1;
                while (positions) {
                    const int aPos = __builtin_ctzll(positions); positions &= positions - 1;
                    for (int off = 0; off <= K; ++off) {
                        const int y0 = aPos - (rr - off);
                        for (int e = -D; e <= D; ++e) {
                            const int y = y0 + e;
                            if (y >= 0 && y <= yMax) act[off] |= uint64_t(1) << y;
                        }
                    }
                }
            }
            for (int off = 0; off <= K; ++off) {
                act[off] &= yLimit;
                if (remaining() <= static_cast<size_t>(off)) continue;
                const size_t sp = left + static_cast<size_t>(off);
                const int avail = static_cast<int>(remaining() - static_cast<size_t>(off));
                uint64_t yMask = act[off];
                while (yMask) {
                    const int y = __builtin_ctzll(yMask); yMask &= yMask - 1;
                    const int Xmax = L - y;
                    int* e = memoEntry(slot, off, y);
                    int* postJ = e; int* postC = e + 66; int* preJ = e + 132; int* preC = e + 198;
                    if (D == 0) {                                   // 累積ハミング(端固定なし)
                        for (int x = 0; x <= Xmax; ++x) { postJ[x] = postC[x] = preJ[x] = preC[x] = 0; }
                        int mm = 0;
                        const int lim = std::min(Xmax, avail);
                        for (int x = 1; x <= lim; ++x) {
                            if (!isIUPACMatch(sequence[sp + x - 1], adapter[y + x - 1])) ++mm;
                            if (mm <= allowedMismatches(x)) { postJ[x] = preJ[x] = x; postC[x] = preC[x] = mm; }
                        }
                    } else {
                        sliceAll(adapter, y, sequence, sp, avail, Xmax, partial, postJ, postC, preJ, preC);
                    }
                }
            }
        };

        auto unifiedPass = [&](size_t adapterIdx, Cand& mainBest, Cand& pBest) {
            mainBest = Cand{}; pBest = Cand{};
            const std::string& adapter = adapterArray[adapterIdx].sequence;
            if (remaining() < static_cast<size_t>(matchLength)) return;
            const bool hit = unionGateOK ? gateHas(adapterIdx)
                                         : endGateHit(adapterIdx, sequence, left);
            if (!hit) return;
            const int L = static_cast<int>(adapter.length());
            const int D = std::max(0, maxIndels);
            const int K = maxInwardOffset;
            const int yMax = L - matchLength;              // side0 は x = L-y >= m、-p も x >= m
            if (yMax < 0) return;
            auto addMain = [&](int y, int off, int x, int j, int c) {
                const int sc = candidateScore(adapter, static_cast<size_t>(y), static_cast<size_t>(off), x, j, c);
                Cand cand{sc, off, off + j, c, x, (sc == x - 2 && j != x) ? 1 : 0};
                if (better(cand, mainBest)) mainBest = cand;
            };
            auto addP = [&](int off, int x, int j, int c) {
                Cand cand{x - kErrPenalty * c, off, off + j, c, x};
                if (better(cand, pBest)) pBest = cand;
            };
            // ①② root で(同一位置につき1回だけ)シード走査+照合し、b は root の (off, y+s) を読む
            const int r = rootOf[adapterIdx], sft = rootShift[adapterIdx];
            computeRoot(r);
            const int slot = rootSlot[r];
            const uint64_t yLimit = (yMax >= 63) ? ~uint64_t(0) : ((uint64_t(1) << (yMax + 1)) - 1);
            for (int off = 0; off <= K; ++off) {
                if (remaining() <= static_cast<size_t>(off)) continue;
                // b の起点集合 = root の起点集合を s だけずらしたもの(b 自身のシード集合を含む上位集合。
                // 余分な y は鳩の巣条件により候補を持たない=無損失)
                uint64_t yMask = (rootAct[static_cast<size_t>(slot) * nOffR + off] >> sft) & yLimit;
                while (yMask) {
                    const int y = __builtin_ctzll(yMask); yMask &= yMask - 1;
                    const int Xmax = L - y;                   // side0 の x
                    const int pMax = std::min(L - 1, Xmax);   // -p の上限(従来と同じ)
                    const int* e = memoEntry(slot, off, y + sft);
                    const int* postJ = e; const int* postC = e + 66; const int* preJ = e + 132; const int* preC = e + 198;
                    for (int x = matchLength; x <= Xmax; ++x) {
                        if (partial && x <= pMax && preJ[x]) addP(off, x, preJ[x], preC[x]);
                        if ((y == 0 || x == Xmax) && postJ[x]) addMain(y, off, x, postJ[x], postC[x]);
                    }
                }
            }
            // ③ FIX-E: 全長・内部置換1の gapless rescue(従来 endPass と同一)
            if (D >= 1 && allowedMismatches(L) >= 1) {
                Cand bestR; bool haveR = false;
                for (int off = 0; off <= K; ++off) {
                    if (static_cast<size_t>(off + L) > remaining()) continue;
                    int mmPos = -1, nmm = 0;
                    for (int q = 0; q < L && nmm <= 1; ++q)
                        if (!isIUPACMatch(sequence[left + off + q], adapter[q])) { mmPos = q; ++nmm; }
                    if (nmm == 1 && mmPos >= 2 && mmPos <= L - 3) {
                        Cand rescue{L - 2, off, off + L, 1, L};
                        if (!haveR || better(rescue, bestR)) { bestR = rescue; haveR = true; }
                    }
                }
                if (haveR && mainBest.score >= bestR.score - 1 && better(bestR, mainBest)) mainBest = bestR;
            }
        };

        // ── 一括評価: 同じ left で全アダプターの候補を比較し、最良の1つだけ切る ──
        //   比較は better()(score → cost → gapRescue → off → cut長)。完全同点はアダプター順で先のもの。
        //   1サイクル = メイン(side0+side1)で1回、メインに候補が無い場合のみ -p で1回。
        const size_t nA = adapterArray.size();
        auto take = [&](const Cand& c, int a, Cand& best, int& idx) {
            if (c.cut <= 0) return;
            if (idx < 0 || better(c, best) || (!better(best, c) && a < idx)) { best = c; idx = a; }
        };
        bool again;
        do {
            again = false;
            Cand bestAll; int bestIdx = -1;
            Cand pAll; int pIdx = -1;
            for (size_t a = 0; a < nA; ++a) {
                if (endGateUsable[a]) {
                    Cand mc, pc; unifiedPass(a, mc, pc);
                    take(mc, static_cast<int>(a), bestAll, bestIdx);
                    if (partial) take(pc, static_cast<int>(a), pAll, pIdx);
                } else {
                    take(endPass(a), static_cast<int>(a), bestAll, bestIdx);
                }
            }
            if (bestIdx >= 0) {                          // メインで切れた → -p は捨てる
                left += static_cast<size_t>(bestAll.cut);
                usedAdapterIndex = bestIdx;
                again = recurse;
                continue;
            }
            if (partial) {
                for (size_t a = 0; a < nA; ++a)
                    if (!endGateUsable[a]) take(partialPass(a), static_cast<int>(a), pAll, pIdx);
                if (pIdx >= 0) {
                    left += static_cast<size_t>(pAll.cut);
                    usedAdapterIndex = pIdx;
                    // 連鎖ガード: 0エラー または x >= 2*matchLength のときのみ次サイクルへ
                    again = recurse && ((pAll.cost == 0) || (pAll.x >= 2 * matchLength));
                }
            }
        } while (again && remaining() >= static_cast<size_t>(matchLength));
        return {sequence.substr(left), quality.substr(left), usedAdapterIndex, left};
    }
    std::string reverseString(const std::string& str) {
        std::string reversed = str;
        std::reverse(reversed.begin(), reversed.end());
        return reversed;
    }
};

// ─── Thread worker result ───
struct ThreadResult {
    std::string out1;
    std::string out2;
    std::string singleOut;
    std::vector<AdapterInfo> stats;
    long long internalTrimCount = 0;
    // -l pair-rule counters (PE only): pairs kept 1:1 with one short mate,
    // and pairs silently dropped because both mates fell below min length.
    long long matePassthrough = 0;
    long long pairDroppedBothShort = 0;
};

static void threadWorker(const std::vector<AdapterInfo>& adapterArray,
                         int matchLength, double maxMismatchVal, int maxIndels,
                         bool recurse, bool partial, int minReadLength,
                         bool internalEnable, double seedRatio, int seedFloor, int maxInOff,
                         const std::vector<std::string>& readnames1,
                         const std::vector<std::string>& reads1,
                         const std::vector<std::string>& quals1,
                         const std::vector<std::string>& readnames2,
                         const std::vector<std::string>& reads2,
                         const std::vector<std::string>& quals2,
                         const std::vector<std::string>& orphanNames,
                         const std::vector<std::string>& orphanReads,
                         const std::vector<std::string>& orphanQuals,
                         size_t start, size_t end, bool isPaired,
                         ThreadResult& result) {
    // Create a clean copy with zero trim counts so each thread only counts its own NEW trims
    std::vector<AdapterInfo> cleanAdapter;
    cleanAdapter.reserve(adapterArray.size());
    for (size_t a = 0; a < adapterArray.size(); ++a)
        cleanAdapter.emplace_back(adapterArray[a].name, adapterArray[a].sequence);
    AdapterTrimmer trimmer(cleanAdapter, matchLength, maxMismatchVal, maxIndels, recurse, partial,
                           internalEnable, seedRatio, seedFloor, maxInOff);
    const size_t pairedN = readnames1.size();
    for (size_t i = start; i < end; ++i) {
        if (i >= pairedN) {
            // Orphaned mate (its partner record was malformed/skipped):
            // treated exactly like a pair whose mate fell below min length —
            // trimmed and written to the single output.
            size_t o = i - pairedN;
            auto [trimmedSeq, trimmedQual] = trimmer.trimAdapters(orphanReads[o], orphanQuals[o]);
            if (trimmedSeq.size() >= static_cast<size_t>(minReadLength))
                result.singleOut += orphanNames[o] + "\n" + trimmedSeq + "\n+\n" + trimmedQual + "\n";
            continue;
        }
        if (isPaired) {
            auto [trimmedSeq1, trimmedQual1] = trimmer.trimAdapters(reads1[i], quals1[i]);
            auto [trimmedSeq2, trimmedQual2] = trimmer.trimAdapters(reads2[i], quals2[i]);
            // -l pair rule (cutadapt-compliant): keep the pair 1:1 in t1/t2 when at
            // least one mate reaches min length after trimming; the short mate is
            // passed through as-is. When BOTH mates fall below min length the pair
            // is silently dropped (neither t1/t2 nor -s). -s stays reserved for its
            // existing producers only (orphan mates above).
            if (trimmedSeq1.size() >= static_cast<size_t>(minReadLength) ||
                trimmedSeq2.size() >= static_cast<size_t>(minReadLength)) {
                result.out1 += readnames1[i] + "\n" + trimmedSeq1 + "\n+\n" + trimmedQual1 + "\n";
                result.out2 += readnames2[i] + "\n" + trimmedSeq2 + "\n+\n" + trimmedQual2 + "\n";
                if (trimmedSeq1.size() < static_cast<size_t>(minReadLength) ||
                    trimmedSeq2.size() < static_cast<size_t>(minReadLength))
                    result.matePassthrough++;
            } else {
                result.pairDroppedBothShort++;
            }
        } else {
            auto [trimmedSeq, trimmedQual] = trimmer.trimAdapters(reads1[i], quals1[i]);
            if (trimmedSeq.size() >= static_cast<size_t>(minReadLength))
                result.out1 += readnames1[i] + "\n" + trimmedSeq + "\n+\n" + trimmedQual + "\n";
        }
    }
    result.stats = trimmer.getTrimStats();
    result.internalTrimCount = trimmer.getInternalTrimCount();
}

// ─── Stream readers ───
static bool g_quiet = false;   // -J の2パス目以降は入力の警告を繰り返さない

static bool isGzipFile(const std::string& path) {
    std::ifstream ifs(path, std::ios_base::binary);
    if (!ifs) return false;
    unsigned char buf[2];
    ifs.read(reinterpret_cast<char*>(buf), 2);
    return (ifs.gcount() == 2 && buf[0] == 0x1f && buf[1] == 0x8b);
}

// ─── Streaming line reader (fastp-style): buffered gzread/ifstream with NO line-length limit ───
class FastqLineReader {
private:
    static constexpr size_t BUF_SIZE = 1 << 16; // 64KB decompressed read-ahead
    gzFile gz_ = nullptr;
    std::ifstream ifs_;
    std::string pending_;
    std::string pushback_;
    bool hasPushback_ = false;
    bool eof_ = false;

public:
    bool openGz(const std::string& path) {
        gz_ = gzopen(path.c_str(), "rb");
        return gz_ != nullptr;
    }
    bool openPlain(const std::string& path) {
        ifs_.open(path, std::ios_base::binary);
        return ifs_.is_open();
    }
    void close() {
        if (gz_) { gzclose(gz_); gz_ = nullptr; }
        if (ifs_.is_open()) ifs_.close();
    }
    void pushback(const std::string& line) { pushback_ = line; hasPushback_ = true; }
    // Unbounded getline: assembles lines of any length from buffered reads.
    bool getline(std::string& line) {
        if (hasPushback_) { line.swap(pushback_); hasPushback_ = false; return true; }
        while (true) {
            size_t nl = pending_.find('\n');
            if (nl != std::string::npos) {
                line.assign(pending_, 0, nl);
                pending_.erase(0, nl + 1);
                if (!line.empty() && line.back() == '\r') line.pop_back();
                return true;
            }
            if (eof_) {
                if (!pending_.empty()) {
                    line.swap(pending_);
                    if (!line.empty() && line.back() == '\r') line.pop_back();
                    return true;
                }
                return false;
            }
            char chunk[BUF_SIZE];
            if (gz_) {
                int n = gzread(gz_, chunk, static_cast<unsigned>(BUF_SIZE));
                if (n <= 0) { eof_ = true; continue; }
                pending_.append(chunk, static_cast<size_t>(n));
            } else {
                pending_.resize(pending_.size() + BUF_SIZE);
                ifs_.read(&pending_[pending_.size() - BUF_SIZE], BUF_SIZE);
                std::streamsize got = ifs_.gcount();
                pending_.resize(pending_.size() - BUF_SIZE + static_cast<size_t>(got));
                if (got < static_cast<std::streamsize>(BUF_SIZE)) eof_ = true;
            }
        }
    }
};

// A line qualifies as a sequence line if it is non-empty and purely IUPAC bases.
static bool isDnaLine(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) {
        switch (toupper(static_cast<unsigned char>(c))) {
            case 'A': case 'C': case 'G': case 'T': case 'U': case 'N':
            case 'R': case 'Y': case 'K': case 'M': case 'S': case 'W':
            case 'B': case 'D': case 'H': case 'V': break;
            default: return false;
        }
    }
    return true;
}

// After a malformed record the read position may be out of sync. Scan forward
// for the next plausible record start: a line beginning with '@' whose NEXT
// line is a pure-DNA sequence line. A bare '@'-leading line is NOT trusted as
// a header because quality strings can also start with '@' (Q31+). The
// sequence line is pushed back so the caller reads it next. `candidate`, if
// given, is tried first as the header candidate.
static bool resyncToNextRecord(FastqLineReader& reader, std::string& header,
                               size_t* dropped = nullptr,
                               const std::string* candidate = nullptr) {
    std::string cand;
    bool haveCand = false;
    size_t drop = 0;
    if (candidate && !candidate->empty() && candidate->front() == '@') {
        cand = *candidate;
        haveCand = true;
    }
    std::string line;
    while (true) {
        if (haveCand) {
            if (!reader.getline(line)) { header = cand; if (dropped) *dropped = drop; return true; } // header at EOF
            if (isDnaLine(line)) { header = cand; reader.pushback(line); if (dropped) *dropped = drop; return true; }
            ++drop; // rejected candidate
            haveCand = false;
        }
        if (!reader.getline(line)) { if (dropped) *dropped = drop; return false; }
        if (!line.empty() && line.front() == '@') { cand = line; haveCand = true; }
        else ++drop;
    }
}

// Reads up to maxRecords well-formed records. Malformed records are skipped
// (with a warning) and reading continues at the next plausible record start.
// `skipped` accumulates the number of malformed records dropped.
static size_t readFastqChunk(FastqLineReader& reader, size_t maxRecords,
                             std::vector<std::string>& readnames,
                             std::vector<std::string>& reads,
                             std::vector<std::string>& quals,
                             size_t& skipped) {
    size_t count = 0;
    std::string header, sequence, plus, quality;
    bool haveHeader = false;
    while (count < maxRecords) {
        if (!haveHeader) {
            if (!reader.getline(header)) break;
            if (header.empty() || header[0] != '@') {
                // Out of sync (stray blank/junk line or drift after a skipped
                // record): rescan for the next valid record start.
                size_t dropped = 0;
                if (!resyncToNextRecord(reader, header, &dropped)) break;
                if (dropped > 0) {
                    if (!g_quiet) std::cerr << "\nWarning: lost sync in FASTQ; discarded " << dropped
                              << " unparsable line(s) before the next record." << std::endl;
                    ++skipped;
                }
            }
            haveHeader = true;
        }
        if (!reader.getline(sequence)) break;
        if (!reader.getline(plus)) break;
        if (plus.empty() || plus[0] != '+') {
            if (!g_quiet) std::cerr << "\nWarning: malformed FASTQ at record \"" << header
                      << "\" (missing '+' line); skipping this record." << std::endl;
            ++skipped;
            // Position is untrusted; resync. The '+' slot line may itself be a
            // header (record that lost both seq and '+' lines), so try it.
            size_t dropped = 0;
            if (!resyncToNextRecord(reader, header, &dropped, &plus)) { haveHeader = false; break; }
            if (dropped > 1 && !g_quiet) {
                std::cerr << "\nWarning: discarded " << dropped
                          << " further unparsable line(s) after record \"" << header << "\"." << std::endl;
            }
            continue; // header is set; read its seq/plus/qual
        }
        if (!reader.getline(quality)) break;
        if (sequence.length() != quality.length()) {
            if (!g_quiet) std::cerr << "\nWarning: malformed FASTQ at record \"" << header
                      << "\" (seq/qual length mismatch); skipping this record." << std::endl;
            ++skipped;
            haveHeader = false; // 4 lines consumed -> likely aligned at next record
            continue;
        }
        readnames.push_back(header);
        reads.push_back(sequence);
        quals.push_back(quality);
        ++count;
        haveHeader = false;
    }
    return count;
}

// ─── Paired-end name alignment ───
// ペア判定は「正規化した read ID」の一致で行う(ヘッダー全文は比較しない)。
//   read ID = 先頭の '@' を除き、最初の空白(スペース/タブ)の手前まで。
//             その末尾が "/1" または "/2" なら除く。
// ヘッダーの2番目以降のフィールド(SRA の "length=148"、Illumina の "1:N:0:ACGT"、
// コメント等)は R1/R2 で異なってよい。出力には元のヘッダーをそのまま書く。
// No allocation: compares spans of both names in place.
static inline void readIdSpan(const std::string& s, size_t& b, size_t& e) {
    b = (!s.empty() && s[0] == '@') ? 1 : 0;
    e = b;
    while (e < s.size() && s[e] != ' ' && s[e] != '\t') ++e;
    if (e - b >= 2 && s[e - 2] == '/' && (s[e - 1] == '1' || s[e - 1] == '2')) e -= 2;
}
static bool sameBaseName(const std::string& a, const std::string& b) {
    size_t ab, ae, bb, be;
    readIdSpan(a, ab, ae);
    readIdSpan(b, bb, be);
    return ae - ab == be - bb && std::equal(a.begin() + ab, a.begin() + ae, b.begin() + bb);
}
// Find the entry in names[from..to) whose base name equals `name`; npos if none.
static size_t findBaseName(const std::string& name,
                           const std::vector<std::string>& names, size_t from, size_t to) {
    for (size_t k = from; k < to; ++k)
        if (sameBaseName(name, names[k])) return k;
    return std::string::npos;
}

// ─── Streaming FASTQ writer: plain ofstream or gzwrite stream (fastp-style) ───
static int g_gzipLevel = 4;   // cutadapt default gzip level; -Z sets 1 (same as cutadapt -Z)
class FastqWriter {
private:
    bool isGz_ = false;
    gzFile gz_ = nullptr;
    std::ofstream ofs_;
public:
    bool open(const std::string& path, bool gzipOut) {
        isGz_ = gzipOut;
        if (isGz_) {
            const std::string mode = "wb" + std::to_string(g_gzipLevel);
            gz_ = gzopen(path.c_str(), mode.c_str());
            return gz_ != nullptr;
        }
        ofs_.open(path, std::ios_base::binary);
        return ofs_.is_open();
    }
    void write(const std::string& data) {
        if (data.empty()) return;
        if (isGz_) {
            unsigned offset = 0;
            while (offset < data.size()) {
                int written = gzwrite(gz_, data.data() + offset,
                                      static_cast<unsigned>(data.size() - offset));
                if (written <= 0) {
                    std::cerr << "Error: gzwrite failed" << std::endl;
                    return;
                }
                offset += static_cast<unsigned>(written);
            }
        } else {
            ofs_ << data;
        }
    }
    void close() {
        if (gz_) { gzclose(gz_); gz_ = nullptr; }
        if (ofs_.is_open()) ofs_.close();
    }
    ~FastqWriter() { close(); }
};

// ─── -J ジャンクション救済: 辞書参照・veto 走査・残存判定 ───
struct JIndex {
    const JMap* map = nullptr;
    std::vector<uint64_t> bits;       // 前置フィルター(2^26 bit)
    static constexpr int kBits = 26;
    static inline uint64_t h(uint64_t key) { return (key * 0x9E3779B97F4A7C15ULL) >> (64 - kBits); }
    void build(const JMap& m) {
        map = &m; bits.assign((size_t(1) << kBits) / 64, 0);
        for (const auto& kv : m) { const uint64_t x = h(kv.first); bits[x >> 6] |= uint64_t(1) << (x & 63); }
    }
    inline const JEntry* find(uint64_t key) const {
        const uint64_t x = h(key);
        if (!((bits[x >> 6] >> (x & 63)) & 1)) return nullptr;
        auto it = map->find(key);
        return it == map->end() ? nullptr : &it->second;
    }
};

// veto 走査: 最終配列 S の両向き(トリム空間)で、辞書キーがオフセット q>=1 に現れるリードの上流を ctx と比較し、
//   位置 i(0=境界直前)ごとに「一致」「(ACGT同士で)不一致」を数える(hist[2i]=一致, hist[2i+1]=不一致)。
//   N に当たったら打ち切り、q や ctx 長で見えない位置は数えない。
//   位置 >= H-1 はまとめて H-1 に集計(H-1 = 救済の最大長 maxP、それ以上は判定に不要)。
using JVetoHist = std::unordered_map<uint64_t, std::vector<uint32_t>>;
static void jScanVeto(const std::string& S, const JIndex& ji, int k, int minSupport, int H, JVetoHist& out) {
    const int n = static_cast<int>(S.size());
    if (n < k + 1) return;
    const uint64_t mask = (k >= 32) ? ~uint64_t(0) : ((uint64_t(1) << (2 * k)) - 1);
    auto tally = [&](uint64_t key, const JEntry* je, int q, auto baseAt) {
        const int lim = std::min<int>(q, je->len);
        auto& h = out[key];
        if (h.empty()) h.assign(2 * H, 0);
        // 位置 i < H-1 は位置ごとに集計。位置 >= H-1(= maxP 塩基以上一致)は最後の枠にまとめ、
        // その先で食い違えば不一致、見える範囲で最後まで一致なら一致(判断材料なし)として数える。
        int i = 0;
        for (; i < lim; ++i) {
            const int u = baseAt(i);
            if (u < 0) return;
            const int slot = std::min(i, H - 1);
            if (u != static_cast<int>((je->ctx >> (2 * i)) & 3)) { ++h[2 * slot + 1]; return; }
            if (i < H - 1) ++h[2 * slot];
        }
        if (lim >= H) ++h[2 * (H - 1)];   // ここに来るのは食い違いなし(i == lim)
    };
    uint64_t fw = 0, rc = 0; int run = 0;
    for (int e = 0; e < n; ++e) {               // e = k-mer 終端(含む)
        const int b = jb2(S[e]);
        if (b < 0) { run = 0; fw = rc = 0; continue; }
        fw = ((fw << 2) | static_cast<uint64_t>(b)) & mask;
        rc = (rc >> 2) | (static_cast<uint64_t>(3 - b) << (2 * (k - 1)));
        if (++run < k) continue;
        const int t = e - k + 1;                // S 上の開始位置
        if (t >= 1) {                           // 順向き: q = t, 上流 i 番目 = S[t-1-i]
            const JEntry* je = ji.find(fw);
            if (je && je->count >= static_cast<uint32_t>(minSupport))
                tally(fw, je, t, [&](int i) { return jb2(S[t - 1 - i]); });
        }
        const int q = n - t - k;                // 逆向き: rc(S) 上の開始 q, 上流 i 番目 = comp(S[t+k+i])
        if (q >= 1) {
            const JEntry* je = ji.find(rc);
            if (je && je->count >= static_cast<uint32_t>(minSupport))
                tally(rc, je, q, [&](int i) { const int u = jb2(S[t + k + i]); return u < 0 ? -1 : 3 - u; });
        }
    }
}
// veto 値 = 「不一致が minSupport 本以上、かつその位置を見たリードの kVetoFrac 以上」を満たす最大の位置 g。
//   (残存リードの読み間違いによる散発的な不一致では veto しない。ゲノムが ctx と g 塩基一致して
//    g+1 塩基目で食い違う場合、境界をまたぐゲノム由来リードはすべて同じ位置で不一致になる)
static constexpr double kVetoFrac = 0.1;
static inline uint8_t jVetoFromHist(const std::vector<uint32_t>& h, int minSupport) {
    const int H = static_cast<int>(h.size() / 2);
    int v = 0; bool any = false;
    for (int g = 0; g < H; ++g) {
        const uint32_t ag = h[2 * g], dg = h[2 * g + 1];
        if (dg >= static_cast<uint32_t>(minSupport) && dg >= kVetoFrac * (ag + dg)) { v = g; any = true; }
    }
    return any ? static_cast<uint8_t>(v) : 0;
}

// 残存判定: トリム空間 T の先頭 p 塩基(minResidual<=p<=maxP)が残存か。最長の p を返す(なければ 0)
static int jFindResidual(const std::string& T, const JIndex& ji, const JunctionCfg& cfg, int maxP) {
    const int n = static_cast<int>(T.size());
    const int hi = std::min(maxP, n - cfg.k);
    for (int p = hi; p >= cfg.minResidual; --p) {
        uint64_t key;
        if (!jEncKey(T, static_cast<size_t>(p), cfg.k, key)) continue;
        const JEntry* je = ji.find(key);
        if (!je || je->count < static_cast<uint32_t>(cfg.minSupport)) continue;
        if (p > je->len) continue;
        if (cfg.veto && p <= je->veto) continue;
        bool ok = true;
        for (int i = 0; i < p && ok; ++i) {
            const int u = jb2(T[p - 1 - i]);
            ok = (u >= 0 && u == static_cast<int>((je->ctx >> (2 * i)) & 3));
        }
        if (ok) return p;
    }
    return 0;
}

static inline std::string jRevComp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) {
        switch (c) {
            case 'A': c = 'T'; break; case 'T': c = 'A'; break; case 'C': c = 'G'; break; case 'G': c = 'C'; break;
            case 'R': c = 'Y'; break; case 'Y': c = 'R'; break; case 'K': c = 'M'; break; case 'M': c = 'K'; break;
            case 'B': c = 'V'; break; case 'V': c = 'B'; break; case 'D': c = 'H'; break; case 'H': c = 'D'; break;
            default: break;   // S, W, N はそのまま(入力は正規化済み)
        }
    }
    return r;
}

struct JThreadResult {
    std::string out1, out2, singleOut;
    std::vector<AdapterInfo> stats;
    long long internalTrimCount = 0, matePassthrough = 0, pairDroppedBothShort = 0;
    JLearnMap learn;
    JVetoHist veto;
    long long resc5 = 0, resc3 = 0, rescBases = 0;
    std::array<long long, 32> hist{};
};

class FastqProcessor {
private:
    std::string outputFile1;
    std::string outputFile2;
    std::string singleOutputFile;
    std::vector<AdapterInfo> adapterArray;
    int matchLength;
    int minReadLength;
    double maxMismatchValue;
    int maxIndels;
    bool recurse;
    bool partial;
    bool internalEnable;
    double seedRatio;
    int seedFloor;
    int maxInwardOffset;
    bool isPaired;
    int numThreads;
    bool gzipOut;
    long long internalTrimCount = 0;
    long long matePassthroughCount = 0;
    long long pairDroppedBothShortCount = 0;
    FastqWriter writer1_, writer2_, writerSingle_;
    bool writersOpen_ = false;

    // ── -J ──
    JunctionCfg jcfg_;
    int mode_ = 0;                 // 0=従来(1パス) 1=学習 2=veto走査 3=救済+出力
    std::vector<RecPair> recs_;
    size_t recBase_ = 0;
    JMap jmap_;
    JIndex jidx_;
    JLearnMap learn_;
    size_t learnedAll_ = 0;
    JVetoHist vetoHist_;
    long long jResc5_ = 0, jResc3_ = 0, jRescBases_ = 0;
    std::array<long long, 32> jHist_{};

    void ensureWritersOpen() {
        if (writersOpen_) return;
        auto fail = [](const std::string& p) {
            std::cerr << "Error: Could not open output file: " << p << std::endl;
            std::exit(1);
        };
        if (!writer1_.open(outputFile1, gzipOut)) fail(outputFile1);
        if (isPaired) {
            if (!writer2_.open(outputFile2, gzipOut)) fail(outputFile2);
            if (!writerSingle_.open(singleOutputFile, gzipOut)) fail(singleOutputFile);
        }
        writersOpen_ = true;
    }

public:
    FastqProcessor(const std::string& out1, const std::string& out2,
                   const std::string& single,
                   const std::vector<AdapterInfo>& adapterInfos,
                   int matchLen, int minLen, double maxMismatchVal, int maxIndelsArg,
                   bool rc, bool p, int threads, bool gzout = false,
                   bool internalEn = false, double seedR = 0.7, int seedF = 18, int maxInOff = 0)
        : outputFile1(out1), outputFile2(out2),
          singleOutputFile(single),
          adapterArray(adapterInfos),
          matchLength(matchLen),
          minReadLength(minLen),
          maxMismatchValue(maxMismatchVal),
          maxIndels(maxIndelsArg),
          recurse(rc),
          partial(p),
          isPaired(!out2.empty()),
          numThreads(threads),
          gzipOut(gzout),
          internalEnable(internalEn), seedRatio(seedR), seedFloor(seedF), maxInwardOffset(maxInOff) {}

    ~FastqProcessor() { closeWriters(); }

    void closeWriters() {
        if (!writersOpen_) return;
        writer1_.close();
        writer2_.close();
        writerSingle_.close();
        writersOpen_ = false;
    }

    void setJunction(const JunctionCfg& c) { jcfg_ = c; }
    int jMaxP() const { return std::max(1, std::min(matchLength - 1, kJCtxSlots - 1)); }
    int jCtxMax() const { return std::min(kJCtxSlots, jMaxP() + 8); }
    // パス1後: 支持数 >= -c の境界だけ合意 ctx に変換して残し、学習用の計数は解放
    void finalizeLearn() {
        learnedAll_ = learn_.size();
        jmap_.clear();
        for (const auto& kv : learn_) {
            if (kv.second.count < static_cast<uint32_t>(jcfg_.minSupport)) continue;
            JEntry e = jConsensus(kv.second, jCtxMax());
            if (e.len > 0) jmap_.emplace(kv.first, e);
        }
        JLearnMap().swap(learn_);
    }
    size_t learnedAll() const { return learnedAll_; }
    void finalizeVeto() {
        for (const auto& kv : vetoHist_) {
            auto it = jmap_.find(kv.first);
            if (it != jmap_.end()) it->second.veto = jVetoFromHist(kv.second, jcfg_.minSupport);
        }
        JVetoHist().swap(vetoHist_);
    }
    void setMode(int m) {
        mode_ = m; recBase_ = 0;
        if (m == 2 || m == 3) jidx_.build(jmap_);
    }
    size_t junctionCount(int minSup) const {
        size_t c = 0; for (const auto& kv : jmap_) if (kv.second.count >= static_cast<uint32_t>(minSup)) ++c; return c;
    }
    void dumpJunctions(const std::string& path) const {
        std::ofstream o(path);
        o << "key\tctx(5'->3')\tctx_len\tsupport\tveto\n";
        const char* B = "ACGT";
        for (const auto& kv : jmap_) {
            std::string key(jcfg_.k, 'N'), ctx(kv.second.len, 'N');
            for (int i = 0; i < jcfg_.k; ++i) key[jcfg_.k - 1 - i] = B[(kv.first >> (2 * i)) & 3];
            for (int i = 0; i < kv.second.len; ++i) ctx[kv.second.len - 1 - i] = B[(kv.second.ctx >> (2 * i)) & 3];
            o << key << "\t" << ctx << "\t" << int(kv.second.len) << "\t" << kv.second.count << "\t" << int(kv.second.veto) << "\n";
        }
    }
    size_t vetoCount(int minSup) const {
        size_t c = 0; for (const auto& kv : jmap_) if (kv.second.count >= static_cast<uint32_t>(minSup) && kv.second.veto) ++c; return c;
    }

    // -J 用の1チャンク処理(mode_ 1/2/3)
    void processChunkJ(const std::vector<std::string>& readnames1,
                       const std::vector<std::string>& reads1,
                       const std::vector<std::string>& quals1,
                       const std::vector<std::string>& readnames2,
                       const std::vector<std::string>& reads2,
                       const std::vector<std::string>& quals2,
                       const std::vector<std::string>& orphanNames,
                       const std::vector<std::string>& orphanReads,
                       const std::vector<std::string>& orphanQuals) {
        const size_t pairedN = readnames1.size();
        const size_t total = pairedN + orphanNames.size();
        if (total == 0) return;
        if (mode_ == 1) recs_.resize(recBase_ + total);
        else if (recs_.size() < recBase_ + total) { std::cerr << "Error: -J pass mismatch (record count)" << std::endl; std::exit(1); }
        int nt = std::min(numThreads, static_cast<int>(total));
        if (nt < 1) nt = 1;
        const size_t per = (total + nt - 1) / nt;
        std::vector<JThreadResult> res(nt);
        const int maxP = jMaxP(), ctxMax = jCtxMax();
        auto worker = [&](int tid, size_t start, size_t end) {
            JThreadResult& R = res[tid];
            std::unique_ptr<AdapterTrimmer> tr;
            if (mode_ == 1) {
                std::vector<AdapterInfo> clean;
                for (const auto& a : adapterArray) clean.emplace_back(a.name, a.sequence);
                tr.reset(new AdapterTrimmer(clean, matchLength, maxMismatchValue, maxIndels, recurse, partial,
                                            internalEnable, seedRatio, seedFloor, maxInwardOffset));
            }
            auto finalOf = [&](const std::string& rd, const std::string& ql, const RecState& st,
                               std::string& S, std::string& Q) {
                if (st.b > rd.size() || st.a > st.b) { std::cerr << "Error: -J pass mismatch (read length)" << std::endl; std::exit(1); }
                S.assign(rd, st.a, st.b - st.a); Q.assign(ql, st.a, st.b - st.a);
                for (char& c : S) c = jNorm(c);
            };
            auto rescue = [&](std::string& S, std::string& Q, const RecState& st) {
                int p5 = 0, p3 = 0;
                if (!(st.f & 1)) p5 = jFindResidual(S, jidx_, jcfg_, maxP);
                if (!(st.f & 2)) p3 = jFindResidual(jRevComp(S), jidx_, jcfg_, maxP);
                if (p5) { ++R.resc5; R.rescBases += p5; ++R.hist[p5]; }
                if (p3) { ++R.resc3; R.rescBases += p3; ++R.hist[p3]; }
                if (!p5 && !p3) return;
                const size_t n = S.size();
                if (static_cast<size_t>(p5 + p3) >= n) { S.clear(); Q.clear(); return; }
                S = S.substr(p5, n - p5 - p3); Q = Q.substr(p5, n - p5 - p3);
            };
            std::string S1, Q1, S2, Q2;
            for (size_t i = start; i < end; ++i) {
                RecPair& rp = recs_[recBase_ + i];
                const bool orphan = i >= pairedN;
                const size_t o = i - pairedN;
                const std::string& r1 = orphan ? orphanReads[o] : reads1[i];
                const std::string& q1 = orphan ? orphanQuals[o] : quals1[i];
                const bool two = !orphan && isPaired;
                if (mode_ == 1) {
                    tr->trimAdaptersJ(r1, q1, rp.m[0], R.learn, jcfg_.k, ctxMax);
                    if (two) tr->trimAdaptersJ(reads2[i], quals2[i], rp.m[1], R.learn, jcfg_.k, ctxMax);
                    continue;
                }
                finalOf(r1, q1, rp.m[0], S1, Q1);
                if (two) finalOf(reads2[i], quals2[i], rp.m[1], S2, Q2);
                if (mode_ == 2) {
                    jScanVeto(S1, jidx_, jcfg_.k, jcfg_.minSupport, maxP + 1, R.veto);
                    if (two) jScanVeto(S2, jidx_, jcfg_.k, jcfg_.minSupport, maxP + 1, R.veto);
                    continue;
                }
                // mode 3: 救済 → 従来と同じ出力規則
                rescue(S1, Q1, rp.m[0]);
                if (two) rescue(S2, Q2, rp.m[1]);
                const size_t ml = static_cast<size_t>(minReadLength);
                if (orphan) {
                    if (S1.size() >= ml) R.singleOut += orphanNames[o] + "\n" + S1 + "\n+\n" + Q1 + "\n";
                } else if (isPaired) {
                    if (S1.size() >= ml || S2.size() >= ml) {
                        R.out1 += readnames1[i] + "\n" + S1 + "\n+\n" + Q1 + "\n";
                        R.out2 += readnames2[i] + "\n" + S2 + "\n+\n" + Q2 + "\n";
                        if (S1.size() < ml || S2.size() < ml) R.matePassthrough++;
                    } else R.pairDroppedBothShort++;
                } else {
                    if (S1.size() >= ml) R.out1 += readnames1[i] + "\n" + S1 + "\n+\n" + Q1 + "\n";
                }
            }
            if (mode_ == 1) { R.stats = tr->getTrimStats(); R.internalTrimCount = tr->getInternalTrimCount(); }
        };
        std::vector<std::thread> th;
        for (int t = 0; t < nt; ++t) {
            const size_t st = t * per, en = std::min(st + per, total);
            if (st >= en) break;
            th.emplace_back(worker, t, st, en);
        }
        for (auto& t : th) t.join();
        for (int t = 0; t < nt; ++t) {
            JThreadResult& R = res[t];
            if (mode_ == 1) {
                for (size_t a = 0; a < adapterArray.size() && a < R.stats.size(); ++a)
                    adapterArray[a].trimCount += R.stats[a].trimCount;
                internalTrimCount += R.internalTrimCount;
                for (const auto& kv : R.learn) jLearnMerge(learn_[kv.first], kv.second);
            } else if (mode_ == 2) {
                for (auto& kv : R.veto) {
                    auto& h = vetoHist_[kv.first];
                    if (h.empty()) h = std::move(kv.second);
                    else for (size_t z = 0; z < h.size(); ++z) h[z] += kv.second[z];
                }
            } else {
                ensureWritersOpen();
                writer1_.write(R.out1);
                if (isPaired) { writer2_.write(R.out2); writerSingle_.write(R.singleOut); }
                matePassthroughCount += R.matePassthrough;
                pairDroppedBothShortCount += R.pairDroppedBothShort;
                jResc5_ += R.resc5; jResc3_ += R.resc3; jRescBases_ += R.rescBases;
                for (int p = 0; p < 32; ++p) jHist_[p] += R.hist[p];
            }
        }
        recBase_ += total;
    }

    void processChunk(const std::vector<std::string>& readnames1,
                      const std::vector<std::string>& reads1,
                      const std::vector<std::string>& quals1,
                      const std::vector<std::string>& readnames2,
                      const std::vector<std::string>& reads2,
                      const std::vector<std::string>& quals2,
                      const std::vector<std::string>& orphanNames = {},
                      const std::vector<std::string>& orphanReads = {},
                      const std::vector<std::string>& orphanQuals = {}) {
        if (mode_ != 0) {
            processChunkJ(readnames1, reads1, quals1, readnames2, reads2, quals2, orphanNames, orphanReads, orphanQuals);
            return;
        }
        size_t total = readnames1.size() + orphanNames.size();
        if (total == 0) return;
        int numThreadsActual = std::min(numThreads, (int)total);
        if (numThreadsActual < 1) numThreadsActual = 1;
        size_t recordsPerThread = (total + numThreadsActual - 1) / numThreadsActual;
        std::vector<ThreadResult> results(numThreadsActual);
        std::vector<std::thread> threads;
        threads.reserve(numThreadsActual);
        for (int t = 0; t < numThreadsActual; ++t) {
            size_t start = t * recordsPerThread;
            size_t end = std::min(start + recordsPerThread, total);
            if (start >= end) break;
            threads.emplace_back(threadWorker,
                std::cref(adapterArray),
                matchLength, maxMismatchValue, maxIndels,
                recurse, partial, minReadLength,
                internalEnable, seedRatio, seedFloor, maxInwardOffset,
                std::cref(readnames1), std::cref(reads1), std::cref(quals1),
                std::cref(readnames2), std::cref(reads2), std::cref(quals2),
                std::cref(orphanNames), std::cref(orphanReads), std::cref(orphanQuals),
                start, end, isPaired,
                std::ref(results[t]));
        }
        for (auto& t : threads) t.join();

        ensureWritersOpen();
        for (int t = 0; t < numThreadsActual; ++t) {
            writer1_.write(results[t].out1);
            if (isPaired) {
                writer2_.write(results[t].out2);
                writerSingle_.write(results[t].singleOut);
            }
        }

        for (int t = 0; t < numThreadsActual; ++t) {
            for (size_t a = 0; a < adapterArray.size() && a < results[t].stats.size(); ++a)
                adapterArray[a].trimCount += results[t].stats[a].trimCount;
            internalTrimCount += results[t].internalTrimCount;
            matePassthroughCount += results[t].matePassthrough;
            pairDroppedBothShortCount += results[t].pairDroppedBothShort;
        }
    }

    std::vector<AdapterInfo> getTrimStats() const { return adapterArray; }

    void printTrimStats() const {
        std::cout << "\n=== Adapter Trimming Statistics ===" << std::endl;
        std::cout << "Adapter Name\tSequence\tTrimmed Reads" << std::endl;
        std::cout << "----------------------------------------" << std::endl;
        size_t totalTrimmed = 0;
        for (const auto& adapter : adapterArray) {
            std::cout << adapter.name << "\t" << adapter.sequence << "\t" << adapter.trimCount << std::endl;
            totalTrimmed += adapter.trimCount;
        }
        std::cout << "----------------------------------------" << std::endl;
        std::cout << "Total trimmed reads: " << totalTrimmed << std::endl;
        if (internalEnable) std::cout << "Internal TSO trims: " << internalTrimCount << std::endl;
        if (isPaired) {
            std::cout << "mate_passthrough: " << matePassthroughCount << std::endl;
            std::cout << "pair_dropped_both_short: " << pairDroppedBothShortCount << std::endl;
        }
        if (jcfg_.enable) {
            std::cout << "Junction rescue (-J): junctions(support>=" << jcfg_.minSupport << ") " << junctionCount(jcfg_.minSupport)
                      << ", vetoed " << (jcfg_.veto ? vetoCount(jcfg_.minSupport) : 0)
                      << ", rescued 5' ends " << jResc5_ << ", 3' ends " << jResc3_
                      << ", bases " << jRescBases_ << std::endl;
            std::cout << "Junction rescue length histogram (bp:count):";
            for (int p = 1; p < 32; ++p) if (jHist_[p]) std::cout << " " << p << ":" << jHist_[p];
            std::cout << std::endl;
        }
    }

    void writeTrimStatsToFile(const std::string& filename) const {
        std::ofstream outFile(filename);
        if (!outFile.is_open()) {
            std::cerr << "Warning: Could not open statistics file: " << filename << std::endl;
            return;
        }
        outFile << "Adapter_Name\tSequence\tTrimmed_Reads\n";
        size_t totalTrimmed = 0;
        for (const auto& adapter : adapterArray) {
            outFile << adapter.name << "\t" << adapter.sequence << "\t" << adapter.trimCount << "\n";
            totalTrimmed += adapter.trimCount;
        }
        outFile << "Total\tAll_Adapters\t" << totalTrimmed << "\n";
        if (internalEnable) outFile << "Internal_TSO_Trimmed_Fragments\t" << internalTrimCount << "\n";
        if (isPaired) {
            outFile << "mate_passthrough\t" << matePassthroughCount << "\n";
            outFile << "pair_dropped_both_short\t" << pairDroppedBothShortCount << "\n";
        }
        if (jcfg_.enable) {
            outFile << "junction_keys\t" << junctionCount(jcfg_.minSupport) << "\n";
            outFile << "junction_vetoed_keys\t" << (jcfg_.veto ? vetoCount(jcfg_.minSupport) : 0) << "\n";
            outFile << "junction_rescued_5prime\t" << jResc5_ << "\n";
            outFile << "junction_rescued_3prime\t" << jResc3_ << "\n";
            outFile << "junction_rescued_bases\t" << jRescBases_ << "\n";
            for (int p = 1; p < 32; ++p)
                if (jHist_[p]) outFile << "junction_rescued_len_" << p << "\t" << jHist_[p] << "\n";
        }
        outFile.close();
        std::cout << "Trimming statistics written to: " << filename << std::endl;
    }
};

// Read multi-FASTA adapter file
std::vector<AdapterInfo> readAdaptersFromFASTA(const std::string& filename) {
    std::ifstream file(filename);
    if (!file.is_open())
        throw std::runtime_error("Could not open adapter file: " + filename);
    std::vector<AdapterInfo> adapters;
    std::string line, currentSequence, currentName;
    bool inSequence = false;
    while (std::getline(file, line)) {
        line.erase(0, line.find_first_not_of(" \t\r\n"));
        line.erase(line.find_last_not_of(" \t\r\n") + 1);
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!currentSequence.empty() && !currentName.empty()) {
                currentSequence.erase(
                    std::remove_if(currentSequence.begin(), currentSequence.end(), ::isspace),
                    currentSequence.end());
                adapters.emplace_back(currentName, currentSequence);
                currentSequence.clear();
            }
            currentName = line.substr(1);
            size_t spacePos = currentName.find_first_of(" \t");
            if (spacePos != std::string::npos)
                currentName = currentName.substr(0, spacePos);
            inSequence = true;
            continue;
        }
        if (inSequence) currentSequence += line;
    }
    if (!currentSequence.empty() && !currentName.empty()) {
        currentSequence.erase(
            std::remove_if(currentSequence.begin(), currentSequence.end(), ::isspace),
            currentSequence.end());
        adapters.emplace_back(currentName, currentSequence);
    }
    return adapters;
}

// ─── Main ───
int main(int argc, char* argv[]) {
    std::string inputFile1, inputFile2, outputFile1, outputFile2, singleOutputFile, adapterFile;
    int matchLength = 10;
    int minReadLength = 0;
    double maxMismatchValue = 0.05;
    int maxIndels = 1;
    bool recurse = false;
    bool partial = false;
    bool gzipout = false;
    bool internalEnable = false;
    double seedRatio = 0.7;
    int seedFloor = 18;
    int maxInwardOffset = 6;
    int numThreads = 1;
    JunctionCfg jcfg;
    std::vector<AdapterInfo> adapterArray;

    int opt;
    while ((opt = getopt(argc, argv, "i:I:o:O:s:f:m:l:n:D:t:xR:F:K:rpgZhJj:c:P:V")) != -1) {
        switch (opt) {
            case 'i': inputFile1 = optarg; break;
            case 'I': inputFile2 = optarg; break;
            case 'o': outputFile1 = optarg; break;
            case 'O': outputFile2 = optarg; break;
            case 's': singleOutputFile = optarg; break;
            case 'f': adapterFile = optarg; break;
            case 'm': matchLength = std::stoi(optarg); break;
            case 'l': minReadLength = std::stoi(optarg); break;
            case 'n': maxMismatchValue = std::stod(optarg); break;
            case 'D': maxIndels = std::stoi(optarg); break;
            case 't': numThreads = std::stoi(optarg); break;
            case 'x': internalEnable = true; break;
            case 'R': seedRatio = std::stod(optarg); break;
            case 'F': seedFloor = std::stoi(optarg); break;
            case 'K': maxInwardOffset = std::stoi(optarg); break;
            case 'r': recurse = true; break;
            case 'p': partial = true; break;
            case 'g': gzipout = true; break;
            case 'Z': g_gzipLevel = 1; break;
            case 'J': jcfg.enable = true; break;
            case 'j': jcfg.k = std::stoi(optarg); break;
            case 'c': jcfg.minSupport = std::stoi(optarg); break;
            case 'P': jcfg.minResidual = std::stoi(optarg); break;
            case 'V': jcfg.veto = false; break;
            case 'h':
                std::cout << "Usage: ./trimTSO [args]\n"
                          << "-------required args-------\n"
                          << "-i [input.fastq(.gz)]\n"
                          << "-o [output]\n"
                          << "-f [adapterfile(multiFASTA)]\n\n"
                          << "-------optional args-------\n"
                          << "-I [input_reverse.fastq(.gz)] (paired-end)\n"
                          << "-O [reverse_output]\n"
                          << "-s [single_output]\n"
                          << "-m min_match_length (default: 10)\n"
                          << "-l min_read_length (default: 0)\n"
                          << "-n mismatch count (>=1) or mismatch rate per window (<1, e.g. 0.05) (default: 0.05)\n"
                          << "-D max_indels_for_end_trim: indels count as errors within -n budget; fewest errors wins, ties -> longest (default: 1; 0 = mismatches only)\n"
                          << "-K max_inward_offset_bp_for_end_trim (default: 6)\n"
                          << "-t num_threads (default: 1)\n"
                          << "-r trim recursively (default: false)\n"
                          << "-p trim partial adapters (default: false)\n"
                          << "-g gzip output, streamed directly to .fastq.gz (default: false)\n"
                          << "-Z with -g, use gzip level 1 instead of 4 (faster, larger files; same as cutadapt -Z)\n\n"
                          << "-------junction rescue (off by default; without -J output is identical to v3fixP)-------\n"
                          << "-J enable junction rescue: learn adapter/insert junctions from trimmed ends, then trim\n"
                          << "   residual adapter shorter than -m (1..m-1 bp) at untrimmed ends whose next -j bases match\n"
                          << "   a learned junction and whose residual equals the bases seen before that junction.\n"
                          << "   Reads the input 3 times (2 with -V). Useful for tiled-PCR primer remnants.\n"
                          << "-j junction key length, 12..32 (default: 30)\n"
                          << "-c min reads supporting a junction (default: 2)\n"
                          << "-P min residual length to trim (default: 1)\n"
                          << "-V disable ambiguity veto (by default a junction is not used for residual length p when\n"
                          << "   a read spanning it shows genomic sequence equal to the residual for p bases)\n";
                return 1;
            default:
                std::cerr << "Unknown option: " << char(opt) << "\n";
                return 1;
        }
    }

    if (internalEnable && (seedRatio <= 0 || seedRatio > 1.0 || seedFloor < 4)) {
        std::cerr << "Error: -R must be in (0,1] and -F must be >= 4 when -x is enabled" << std::endl;
        return 1;
    }
    if (maxIndels < 0 || maxIndels > 3) {
        std::cerr << "Error: -D must be in [0,3]" << std::endl;
        return 1;
    }
    if (jcfg.enable) {
        if (jcfg.k < 12 || jcfg.k > 32) { std::cerr << "Error: -j must be in [12,32]" << std::endl; return 1; }
        if (jcfg.minSupport < 1) { std::cerr << "Error: -c must be >= 1" << std::endl; return 1; }
        if (jcfg.minResidual < 1) { std::cerr << "Error: -P must be >= 1" << std::endl; return 1; }
        if (matchLength < 2) { std::cerr << "Error: -J needs -m >= 2" << std::endl; return 1; }
    }
    if (maxInwardOffset < 0) {
        std::cerr << "Error: -K must be >= 0" << std::endl;
        return 1;
    }
    if (inputFile1.empty() || outputFile1.empty() || adapterFile.empty()) {
        std::cerr << "Error: Missing required arguments (-i, -o, -f)" << std::endl;
        return 1;
    }
    if (!inputFile2.empty() && outputFile2.empty()) {
        std::cerr << "Error: -O is required when -I is specified" << std::endl;
        return 1;
    }
    if (!inputFile2.empty() && singleOutputFile.empty()) {
        std::cerr << "Error: -s is required for paired-end data" << std::endl;
        return 1;
    }

    std::string outputExt = gzipout ? ".fastq.gz" : ".fastq";
    std::string statsFile = outputFile1 + "_trimming_stats.txt";
    outputFile1 = outputFile1 + outputExt;
    if (!outputFile2.empty()) {
        outputFile2 = outputFile2 + outputExt;
        singleOutputFile = singleOutputFile + outputExt;
    }

    std::cout << "Configuration:\n"
              << "Input file 1: " << inputFile1 << "\n";
    if (!inputFile2.empty())
        std::cout << "Input file 2: " << inputFile2 << "\n"
                  << "Output file 2: " << outputFile2 << "\n"
                  << "Single output: " << singleOutputFile << "\n";
    std::cout << "Output file 1: " << outputFile1 << "\n"
              << "Adapter file: " << adapterFile << "\n"
              << "Match length: " << matchLength << "\n"
              << "Min read length: " << minReadLength << "\n";
    std::cout << "Max mismatches: " << maxMismatchValue << "\n"
              << "Max indels (end trim): " << maxIndels << "\n";
    std::cout << "Recursive: " << (recurse ? "true" : "false") << "\n"
              << "Partial: " << (partial ? "true" : "false") << "\n"
              << "Gzip output: " << (gzipout ? ("true (level " + std::to_string(g_gzipLevel) + ")") : std::string("false")) << "\n"
              << "Threads: " << numThreads << "\n";
    if (jcfg.enable)
        std::cout << "Junction rescue: on (k=" << jcfg.k << ", min support=" << jcfg.minSupport
                  << ", residual " << jcfg.minResidual << ".." << std::max(1, std::min(matchLength - 1, kJCtxSlots - 1))
                  << " bp, veto=" << (jcfg.veto ? "on" : "off") << ")\n";

    try { adapterArray = readAdaptersFromFASTA(adapterFile); }
    catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }
    if (adapterArray.empty()) {
        std::cerr << "Error: No adapter sequences found." << std::endl;
        return 1;
    }
    std::cout << "Loaded " << adapterArray.size() << " adapter sequences:" << std::endl;
    for (const auto& adapter : adapterArray)
        std::cout << adapter.name << ": " << adapter.sequence << std::endl;

    FastqProcessor processor(outputFile1, outputFile2, singleOutputFile,
                             adapterArray, matchLength, minReadLength,
                             maxMismatchValue, maxIndels, recurse, partial, numThreads, gzipout, internalEnable, seedRatio, seedFloor, maxInwardOffset);
    processor.setJunction(jcfg);

    size_t recordsPerChunk = static_cast<size_t>(numThreads) * 100000ULL;
    bool isPaired = !inputFile2.empty();

    std::cout << "Processing (records per chunk: " << recordsPerChunk << ")..." << std::endl;
    // Remove existing output files before starting
    auto removeIfExists = [](const std::string& path) {
        if (std::filesystem::exists(path)) {
            std::filesystem::remove(path);
            std::cout << "Removed existing file: " << path << std::endl;
        }
    };
    removeIfExists(outputFile1);
    if (isPaired) {
        removeIfExists(outputFile2);
        removeIfExists(singleOutputFile);
    }
    removeIfExists(statsFile);
    size_t totalProcessed = 0, totalSkipped = 0, totalOrphans = 0;
    std::string passLabel;
    // 入力を先頭から読み直して1パス実行(-J なしは mode 0 の1回だけ = 従来と同一処理)
    auto runPass = [&](int mode) -> bool {
        processor.setMode(mode);
        bool input1IsGzip = isGzipFile(inputFile1);
        bool input2IsGzip = inputFile2.empty() ? false : isGzipFile(inputFile2);

        FastqLineReader reader1, reader2;
        if (input1IsGzip) {
            if (!reader1.openGz(inputFile1)) { std::cerr << "Error: Could not open gzip: " << inputFile1 << std::endl; return false; }
        } else {
            if (!reader1.openPlain(inputFile1)) { std::cerr << "Error: Could not open: " << inputFile1 << std::endl; return false; }
        }
        if (!inputFile2.empty()) {
            if (input2IsGzip) {
                if (!reader2.openGz(inputFile2)) { std::cerr << "Error: Could not open gzip: " << inputFile2 << std::endl; return false; }
            } else {
                if (!reader2.openPlain(inputFile2)) { std::cerr << "Error: Could not open: " << inputFile2 << std::endl; return false; }
            }
        }

        std::vector<std::string> chunkN1, chunkR1, chunkQ1, chunkN2, chunkR2, chunkQ2;
        // Carry-over buffers: records whose mates are not loaded yet (one side may
        // run ahead of the other after malformed records are skipped).
        std::vector<std::string> pendN1, pendR1, pendQ1, pendN2, pendR2, pendQ2;
        totalProcessed = 0;
        totalSkipped = 0;
        totalOrphans = 0;
        size_t orphanWarnings = 0;
        bool eof1 = false, eof2 = false;
        bool positional = false, nameModeChecked = false;

        while (true) {
            chunkN1.clear(); chunkR1.clear(); chunkQ1.clear();
            chunkN2.clear(); chunkR2.clear(); chunkQ2.clear();

            size_t n1 = readFastqChunk(reader1, recordsPerChunk, chunkN1, chunkR1, chunkQ1, totalSkipped);
            if (n1 < recordsPerChunk) eof1 = true;

            if (!isPaired) {
                if (n1 == 0) break; // 0 = true EOF (bad records are skipped internally)
                processor.processChunk(chunkN1, chunkR1, chunkQ1, chunkN2, chunkR2, chunkQ2);
                totalProcessed += n1;
                std::cout << "\r" << passLabel << "Processed " << totalProcessed << " reads" << std::flush;
                continue;
            }

            size_t n2 = readFastqChunk(reader2, recordsPerChunk, chunkN2, chunkR2, chunkQ2, totalSkipped);
            if (n2 < recordsPerChunk) eof2 = true;

            pendN1.insert(pendN1.end(), chunkN1.begin(), chunkN1.end());
            pendR1.insert(pendR1.end(), chunkR1.begin(), chunkR1.end());
            pendQ1.insert(pendQ1.end(), chunkQ1.begin(), chunkQ1.end());
            pendN2.insert(pendN2.end(), chunkN2.begin(), chunkN2.end());
            pendR2.insert(pendR2.end(), chunkR2.begin(), chunkR2.end());
            pendQ2.insert(pendQ2.end(), chunkQ2.begin(), chunkQ2.end());

            // One-time check: do the two files share read names? If not, fall back
            // to positional pairing so unrelated naming conventions still work.
            if (!nameModeChecked && pendN1.size() >= 2 && pendN2.size() >= 2) {
                size_t chk = std::min(std::min(pendN1.size(), pendN2.size()), static_cast<size_t>(1000));
                size_t matches = 0;
                for (size_t k = 0; k < chk; ++k)
                    if (sameBaseName(pendN1[k], pendN2[k])) ++matches;
                if (matches * 10 < chk) {
                    positional = true;
                    if (!g_quiet) std::cerr << "\nWarning: read names do not correspond between -i and -I; "
                                 "falling back to positional pairing." << std::endl;
                }
                nameModeChecked = true;
            }

            std::vector<std::string> pairN1, pairR1, pairQ1, pairN2, pairR2, pairQ2;
            std::vector<std::string> orphN, orphR, orphQ;

            auto warnOrphan = [&](const std::string& nm) {
                if (orphanWarnings < 10 && !g_quiet) {
                    ++orphanWarnings;
                    std::cerr << "\nWarning: mate of \"" << nm
                              << "\" was lost; writing it to single output." << std::endl;
                }
            };
            auto orphanFrom1 = [&](size_t a, size_t b) {
                for (size_t k = a; k < b; ++k) { warnOrphan(pendN1[k]);
                    orphN.push_back(std::move(pendN1[k])); orphR.push_back(std::move(pendR1[k])); orphQ.push_back(std::move(pendQ1[k])); }
            };
            auto orphanFrom2 = [&](size_t a, size_t b) {
                for (size_t k = a; k < b; ++k) { warnOrphan(pendN2[k]);
                    orphN.push_back(std::move(pendN2[k])); orphR.push_back(std::move(pendR2[k])); orphQ.push_back(std::move(pendQ2[k])); }
            };

            size_t i = 0, j = 0;
            const size_t s1 = pendN1.size(), s2 = pendN2.size();

            if (positional) {
                size_t m = std::min(s1, s2);
                for (size_t k = 0; k < m; ++k) {
                    pairN1.push_back(std::move(pendN1[k])); pairR1.push_back(std::move(pendR1[k])); pairQ1.push_back(std::move(pendQ1[k]));
                    pairN2.push_back(std::move(pendN2[k])); pairR2.push_back(std::move(pendR2[k])); pairQ2.push_back(std::move(pendQ2[k]));
                }
                i = m; j = m;
                if (eof2) { orphanFrom1(i, s1); i = s1; }
                if (eof1) { orphanFrom2(j, s2); j = s2; }
            } else {
                // Name-based alignment: both files preserve the same record order,
                // so mismatches come from records skipped as malformed on one side.
                while (i < s1 && j < s2) {
                    if (sameBaseName(pendN1[i], pendN2[j])) {
                        pairN1.push_back(std::move(pendN1[i])); pairR1.push_back(std::move(pendR1[i])); pairQ1.push_back(std::move(pendQ1[i]));
                        pairN2.push_back(std::move(pendN2[j])); pairR2.push_back(std::move(pendR2[j])); pairQ2.push_back(std::move(pendQ2[j]));
                        ++i; ++j;
                    } else {
                        size_t k = findBaseName(pendN1[i], pendN2, j + 1, s2);
                        if (k != std::string::npos) {
                            orphanFrom2(j, k); j = k; // pendN1[i]'s mate is at k; j..k-1 are orphans
                        } else {
                            size_t l = findBaseName(pendN2[j], pendN1, i + 1, s1);
                            if (l != std::string::npos) {
                                orphanFrom1(i, l); i = l;
                            } else if (eof1 && eof2) {
                                orphanFrom1(i, i + 1); ++i; orphanFrom2(j, j + 1); ++j;
                            } else if (eof2) {
                                orphanFrom1(i, i + 1); ++i; // no more R2 data will arrive
                            } else if (eof1) {
                                orphanFrom2(j, j + 1); ++j; // no more R1 data will arrive
                            } else {
                                break; // mates may still arrive in later chunks; wait
                            }
                        }
                    }
                }
                if (i < s1 && eof2) { orphanFrom1(i, s1); i = s1; }
                if (j < s2 && eof1) { orphanFrom2(j, s2); j = s2; }
            }

            auto erasePrefix = [](std::vector<std::string>& v, size_t n) {
                v.erase(v.begin(), v.begin() + n);
            };
            erasePrefix(pendN1, i); erasePrefix(pendR1, i); erasePrefix(pendQ1, i);
            erasePrefix(pendN2, j); erasePrefix(pendR2, j); erasePrefix(pendQ2, j);

            totalOrphans += orphN.size();
            processor.processChunk(pairN1, pairR1, pairQ1, pairN2, pairR2, pairQ2, orphN, orphR, orphQ);
            totalProcessed += pairN1.size() + orphN.size();
            std::cout << "\r" << passLabel << "Processed " << totalProcessed << " reads" << std::flush;

            if (eof1 && eof2 && pendN1.empty() && pendN2.empty()) break;
            if (n1 == 0 && n2 == 0 && pendN1.empty() && pendN2.empty()) break; // safety
        }
        reader1.close();
        reader2.close();
        return true;
    };
    if (!jcfg.enable) {
        if (!runPass(0)) return 1;
    } else {
        const int nPass = jcfg.veto ? 3 : 2;
        passLabel = "[pass 1/" + std::to_string(nPass) + " learn] ";
        if (!runPass(1)) return 1;
        processor.finalizeLearn();
        std::cout << "\nLearned junction keys: " << processor.learnedAll() << " (usable with support>=" << jcfg.minSupport
                  << " and consistent context: " << processor.junctionCount(jcfg.minSupport) << ")" << std::endl;
        g_quiet = true;
        if (jcfg.veto) {
            passLabel = "[pass 2/3 veto] ";
            if (!runPass(2)) return 1;
            processor.finalizeVeto();
            std::cout << "\nVetoed junction keys: " << processor.vetoCount(jcfg.minSupport) << std::endl;
        }
        if (const char* dp = std::getenv("TRIMTSO_JDUMP")) processor.dumpJunctions(dp);   // 診断用(未文書)
        passLabel = "[pass " + std::to_string(nPass) + "/" + std::to_string(nPass) + " rescue+write] ";
        if (!runPass(3)) return 1;
    }
    std::cout << "\nCompleted" << std::endl;
    if (totalSkipped > 0)
        std::cout << "Skipped " << totalSkipped << " malformed record(s); remaining reads were output normally." << std::endl;
    if (totalOrphans > 0)
        std::cout << "Orphaned mates (partner lost) written to single output: " << totalOrphans << std::endl;

    processor.closeWriters();

    processor.printTrimStats();

    processor.writeTrimStatsToFile(statsFile);

    return 0;
}
