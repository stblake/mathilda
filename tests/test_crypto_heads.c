/* Unit tests for the cryptography-review heads (review item 13, v0.7000):
 *
 *   ModularInverse[k, n]   the r with k r == 1 (mod n); Gaussian integers too
 *   KroneckerSymbol[n, m]  the Kronecker symbol (shares JacobiSymbol's core)
 *   Hash[s, type, format]  MD5 / SHA-1 / SHA-2 / SHA-3 / Keccak / CRC32 /
 *                          Adler32 digests of a string or ByteArray
 *
 * The reference values in the first three groups were read off the reference
 * implementation. The digest vectors come from Python's hashlib / zlib over
 * messages whose lengths straddle every block and padding boundary (55-57 and
 * 63-65 for the 64-byte blocks, 111-113 and 127-129 for SHA-512, 135-137 and
 * 143-144 for the SHA3 rates). */

#include "test_utils.h"
#include "expr.h"
#include "parse.h"
#include "eval.h"
#include "symtab.h"
#include "core.h"
#include "print.h"
#include <stdio.h>
#include <string.h>

static void check(const char* in, const char* want) { assert_eval_eq(in, want, 0); }

static void test_modular_inverse(void) {
    check("ModularInverse[3, 7]", "5");
    check("ModularInverse[-3, 7]", "2");
    check("ModularInverse[3, -7]", "-2");
    check("ModularInverse[1, 1]", "0");
    check("ModularInverse[7, -1]", "0");
    check("ModularInverse[2^100 + 1, 2^127 - 1]", "97318107564865470132229292132058043245");
    check("ModularInverse[3, 2 + 5 I]", "-2 - I");
    check("Attributes[ModularInverse]", "{Protected}");
    /* messages: each leaves the call unevaluated */
    check("Quiet[ModularInverse[2, 4]]", "ModularInverse[2, 4]");
    check("Check[ModularInverse[2, 4], \"ninv\", ModularInverse::ninv]", "\"ninv\"");
    check("Check[ModularInverse[2, 0], \"intnz\", ModularInverse::intnz]", "\"intnz\"");
    check("Check[ModularInverse[{2, 3}, 7], \"minv\", ModularInverse::minv]", "\"minv\"");
    check("Check[ModularInverse[3/2, 7], \"minv\", ModularInverse::minv]", "\"minv\"");
    check("Check[ModularInverse[2 + I, 5], \"ninv\", ModularInverse::ninv]", "\"ninv\"");
    /* machine path == GMP path == the definition, signs of both arguments */
    check("SeedRandom[1]; And @@ Table[With[{a = RandomInteger[{-10^12, 10^12}], m = RandomInteger[{2, 10^12}] "
          "RandomChoice[{-1, 1}]}, If[GCD[a, m] == 1, With[{r = ModularInverse[a, m]}, Mod[a r - 1, m] == 0 && "
          "If[m > 0, 0 <= r < m, m < r <= 0] && r == ModularInverse[a + 2^64 m, m]], True]], {2000}]", "True");
    /* Compile: same values; no inverse bails to the interpreter's message */
    check("f = Compile[{{a, _Integer}, {m, _Integer}}, ModularInverse[a, m]]; {f[3, 7], f[3, -7], f[-3, 7]}",
          "{5, -2, 2}");
    check("Quiet[f[2, 4]]", "ModularInverse[2, 4]");
    check("Lookup[CompileDiagnostics[{{a, _Integer}, {m, _Integer}}, ModularInverse[a, m]], \"Compiled\"]", "True");
}

static void test_kronecker_symbol(void) {
    check("KroneckerSymbol[3, 8]", "-1");
    check("KroneckerSymbol[-5, -12]", "-1");
    check("KroneckerSymbol[2, 0]", "0");
    check("Attributes[KroneckerSymbol]", "{Listable, Protected}");
    check("MatchQ[KroneckerSymbol[3., 8], HoldPattern[KroneckerSymbol[_Real, 8]]]", "True");
    check("KroneckerSymbol[x, 8]", "KroneckerSymbol[x, 8]");
    check("v = Range[-500, 500]; {Developer`PackedArrayQ[KroneckerSymbol[v, 12]], "
          "KroneckerSymbol[v, 12] === Table[KroneckerSymbol[k, 12], {k, -500, 500}] === JacobiSymbol[v, 12]}",
          "{True, True}");
    check("KroneckerSymbol[NDArray[{3, 5}, DataType -> \"int64\"], 8]", "NDArray[{-1, -1}]");
    check("KroneckerSymbol[2^200 + 1, 2^127 - 1] == JacobiSymbol[2^200 + 1, 2^127 - 1]", "True");
    check("Lookup[CompileDiagnostics[{{a, _Integer, 1}, {m, _Integer}}, KroneckerSymbol[a, m]], \"Compiled\"]",
          "True");
}

static void test_hash_reference(void) {
    check("Hash[\"abc\", \"SHA256\", \"HexString\"]",
          "\"ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad\"");
    check("Hash[\"abc\", \"SHA256\"]",
          "84342368487090800366523834928142263660104883695016514377462985829716817089965");
    check("Hash[\"abc\", \"SHA256\", \"DecimalString\"]",
          "\"084342368487090800366523834928142263660104883695016514377462985829716817089965\"");
    check("Hash[\"abc\", \"SHA256\", \"HexStringLittleEndian\"]",
          "\"ad1500f261ff10b49c7a1796a36103b02322ae5dde404141eacf018fbf1678ba\"");
    check("Hash[\"abc\", \"SHA256\", \"Base64Encoding\"]", "\"ungWv48Bz+pBQUDeXa4iI7ADYaOWF3qctBD/YfIAFa0=\"");
    check("Hash[\"abc\", \"MD5\", \"ByteArray\"][[1, ;; 4]]", "{144, 1, 80, 152}");
    check("Hash[ByteArray[{97, 98, 99}], \"SHA256\", \"HexString\"] === Hash[\"abc\", \"SHA256\", \"HexString\"]",
          "True");
    check("Hash[\"\\[Alpha]\", \"MD5\", \"HexString\"]", "\"ab410a966ac148e9b78c65c6cdf301fd\"");
    check("Hash[\"abc\", \"CRC32\"]", "891568578");
    check("Hash[\"abc\", \"Adler32\"]", "38600999");
    check("Hash[\"abc\", \"Keccak256\", \"HexString\"]",
          "\"4e03657aea45a94fc7d47ba826c8d667c0d1e6e33a64a036ec44f58fa12d6c45\"");
    check("Hash[StringJoin[ConstantArray[\"a\", 1000000]], \"SHA256\", \"HexString\"]",
          "\"cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0\"");
    check("Check[Hash[\"abc\", \"Bogus\"], \"inv\", Hash::invhash]", "\"inv\"");
    check("Check[Hash[\"abc\", \"MD5\", \"Bogus\"], \"uf\", Hash::uform]", "\"uf\"");
    check("Hash[\"abc\", \"MD4\"]", "Hash[\"abc\", \"MD4\"]");
    check("IntegerQ[Hash[{1, 2}]] && Hash[{1, 2}] === Hash[{1, 2}, \"Expression\", \"Integer\"]", "True");
}

typedef struct { const char* type; int n; const char* hex; } Vec;
static const Vec VECTORS[] = {
    { "MD5", 0, "d41d8cd98f00b204e9800998ecf8427e" },
    { "MD5", 1, "01abfc750a0c942167651c40d088531d" },
    { "MD5", 55, "43241ef66cf5b2f44e8b3b36e1cf25ed" },
    { "MD5", 56, "d377179c957019d21524968a750be09a" },
    { "MD5", 57, "e7595ce452aedc59321b606b4c5d58c7" },
    { "MD5", 63, "cd0c764cd05f45148f78a63d6b4538c0" },
    { "MD5", 64, "70f1daee74bd931ab9fd825f0eea1de6" },
    { "MD5", 65, "84f01ab579b6357f2749ad22e325f0d9" },
    { "MD5", 111, "5bbb03ef93c370cfe29865431d0c1a2b" },
    { "MD5", 112, "1867360587b55844f555522b76390704" },
    { "MD5", 113, "af54d8f8e5c2e5dab90b87c237f82412" },
    { "MD5", 127, "f63ce9437a2b4c098eadb44dbff584d4" },
    { "MD5", 128, "f5369763bf64f4b2e68f08cacef75f20" },
    { "MD5", 129, "636f10c61e79aec589557c5d8e52c431" },
    { "MD5", 135, "5ded35460719f51c8125b0ff33f7a01a" },
    { "MD5", 136, "c630644874c7d4da32b14d651fdbb609" },
    { "MD5", 137, "9b045573859186879482fe8001f0ff62" },
    { "MD5", 143, "7495279b5d2bc8ca49bdaa076d383748" },
    { "MD5", 144, "ed2a69f2479fa45362d6c3215b1d7f18" },
    { "MD5", 200, "335c79281a696ac9408a6e3a22d0f1c8" },
    { "MD5", 1000, "3f3f94f52a5c25a7e511a13d84cd63e5" },
    { "SHA", 0, "da39a3ee5e6b4b0d3255bfef95601890afd80709" },
    { "SHA", 1, "d08f88df745fa7950b104e4a707a31cfce7b5841" },
    { "SHA", 55, "01a193891055bdd5180bdd4ba1ff8a2520b7e029" },
    { "SHA", 56, "624b377123d356735d8788bb9dc5cf51ac87fdbf" },
    { "SHA", 57, "49dd4456b682aa7aecd63cfd4371e3fd411add2e" },
    { "SHA", 63, "70a87d38ae957f07c0e7f1c57e90f879102b010b" },
    { "SHA", 64, "a0e29221a1b85038fab14a30aa16a72e9ab9baca" },
    { "SHA", 65, "9ade16816ce88e6e45822531ec015d1e9ba53a77" },
    { "SHA", 111, "e5cda51035c57fd9170f7def8f64d912c7ad9ad7" },
    { "SHA", 112, "ac63c3cadb5cb551b2a7dda56d0f9b0aeef94863" },
    { "SHA", 113, "b96b51193657db28ffb94120f6fdd9dbeda95c36" },
    { "SHA", 127, "553a02ea5a7e1629e91a13a882415a0fba01c9a9" },
    { "SHA", 128, "555ec4a0ec866eca1a9776c42326486c042d1c73" },
    { "SHA", 129, "ca9d5a0dc8f70851c90a23bce3558e849655b0dc" },
    { "SHA", 135, "83e793fea8bbc3748c909ded771d13ffc7004574" },
    { "SHA", 136, "e69145f87b08dc24e58b3da8846d2527d8dc0a7c" },
    { "SHA", 137, "d4f7a45b83817ddaa2981e7e7c3c12497bb4ffd0" },
    { "SHA", 143, "1a7ba59d9c6cbfcf329b483183f2e4a909281bb1" },
    { "SHA", 144, "1b3d3923455b547b3d0c2bd4b4f0ff36bf4b9f39" },
    { "SHA", 200, "61f504163bc0e48e2056b32de7e4da259cbfcc9b" },
    { "SHA", 1000, "132637f26d77eb3e195457276c890e98fbaadeb1" },
    { "SHA224", 0, "d14a028c2a3a2bc9476102bb288234c415a2b01f828ea62ac5b3e42f" },
    { "SHA224", 1, "d9910ea9c946d6e897f9395e3485930c01ea28b50ea135ae080e3270" },
    { "SHA224", 55, "d0a4b439c626c44726eeeb93da4fd5376856e4696c627d317476ab9f" },
    { "SHA224", 56, "f6630df557369d64534d30c04a7ce29e8bf028a9137571ed79e2f6d9" },
    { "SHA224", 57, "3a7abcc75dc94316b3535d36cd7f5b1db278e445c316e561ea461319" },
    { "SHA224", 63, "0c2e005a0710b48f79a17f9f63c197ab339281843ae0ac64b70f8e87" },
    { "SHA224", 64, "b5398e4effd15266b232a5a1186fde24aee2a0053ac2228572c27fb8" },
    { "SHA224", 65, "93af238e313811f0f618562ace6f68419e3fa6c59e30013a8e194130" },
    { "SHA224", 111, "d0a94ba4c95c72d1bfe3ca2759860b716d6f5e89d29f53b45c758fd5" },
    { "SHA224", 112, "7f230c2aca25fc0a55b446aa520942e7a0ed034eccb1bc53505579cc" },
    { "SHA224", 113, "58447287f788dc88fce5de8e36f9e9b75158fbe4eb100149ea5cd670" },
    { "SHA224", 127, "f2506060a9010c7a1a08922073b9ce4c6ad55bda150fd0ba26d42fde" },
    { "SHA224", 128, "90ee2dd037164ceb5fa898378863690ab107fd2fe32710646071a783" },
    { "SHA224", 129, "c14950225a747c73cd14b4fd52fb54771e1993fec2f53117bb1aa7cc" },
    { "SHA224", 135, "a4347688a5d4ae01f251818f6a2acdfd8a4303985ebeb53548b84ded" },
    { "SHA224", 136, "7e872dd88a31b9156724617da414733efe4f70205b5ecdf2724d00d9" },
    { "SHA224", 137, "ce463573da90776fb87ae6edbbdf91b10db0cd1a78d4e9a65733de61" },
    { "SHA224", 143, "402b9d251123840a09c9c575ac328b2022b5a07f8c7c6433165e1229" },
    { "SHA224", 144, "65a5aa888081056ef9c3e0022ad6a67e4957b16bf8dc6c28ea29f698" },
    { "SHA224", 200, "73abeeb3598c0b036ffb60c2634390265194970b14f79a92e6e3f107" },
    { "SHA224", 1000, "8efecec115750af7d190a0ce6d7a72c6940aa89a2862168445eb0de1" },
    { "SHA256", 0, "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855" },
    { "SHA256", 1, "334359b90efed75da5f0ada1d5e6b256f4a6bd0aee7eb39c0f90182a021ffc8b" },
    { "SHA256", 55, "e05c74d260a82cc8f5b19a3b1168973649238be5c29a8943bce9010c2825dd06" },
    { "SHA256", 56, "4077c1122654b97cc9741728a7ef780c37997645da27a6de5a300ef2a1e562db" },
    { "SHA256", 57, "1fb191c67fe74555482a619a91c69f8095cde9ef0beab865a308af77dcb96b64" },
    { "SHA256", 63, "2226fa83e28da8d776adb5bea45e79684570aeb6b2b2c3e3ffb37486beee3f9e" },
    { "SHA256", 64, "239202b34cc4eae264ad9eaff9ac829c200f8070a439706b1c00efa64ac609fb" },
    { "SHA256", 65, "7a163407d18b2808a89c6699cd9265d6cd4d098ce7b11f293ee02b516fa4cac9" },
    { "SHA256", 111, "2a474d07939217e91ae76b45c8132a6ea8f91765807693aa3a05f1e87703dd74" },
    { "SHA256", 112, "812a54485d14735493f0b9975055716095d907a8007ea5d4f31374e0230eafa6" },
    { "SHA256", 113, "12ed584fa36747b5ba28736ad8e95390161b7354c9ead0555ee274917553c9fc" },
    { "SHA256", 127, "a3c4d5accb70a8831ad3e2fb07c77fc0ad13d7332bb12008d8439f2b58929e31" },
    { "SHA256", 128, "a40c2d3b1b777ce5decc591f442bc36e94a40cebb4666896e5a0cdcce152c00b" },
    { "SHA256", 129, "433382faaf93c78cdc6abe964444819a8480ea06b21bca259b6064ee524229c2" },
    { "SHA256", 135, "64a9fc53a440db36582955568709e54c7944e18630c426012685c280913df646" },
    { "SHA256", 136, "f8186c83175ea26245e74401efa9f38827750e38c98d045a2a3c1a7293971193" },
    { "SHA256", 137, "88b9c0f3a617c9f3b82a2508ba20312a36447d8c1e8e60aeace64c18cf088511" },
    { "SHA256", 143, "6bfc050b13804b4c43d06e9d28b68cd2fa5c1662d058234b49f040844fc2db3a" },
    { "SHA256", 144, "82f5e2b4c7f941549a6f45ad845ac1bd34116df2fbbeb39b1e986ab486685a11" },
    { "SHA256", 200, "3ede50c113e7bdc921c55d94de3e58f2a362d3a22dcc104bfe85e546f159952a" },
    { "SHA256", 1000, "7f7e719ad759b39be686dba315a0d80f96bf704ab4b00cd7f8511229011417ab" },
    { "SHA384", 0, "38b060a751ac96384cd9327eb1b1e36a21fdb71114be07434c0cc7bf63f6e1da274edebfe76f65fbd51ad2f14898b95b" },
    { "SHA384", 1, "a358579903a7c1e0078bd44dba580eb6ee3be5fc4f65252fd3830c5716261e91c8dfaa316921b9ea30768bc348c5b262" },
    { "SHA384", 55, "d8ee72c63773d35088c7d9aa269c5bf83f2996f0d296d9bfb05908d8a402602b5bd1c7ea1bcdab4d84e8bae14d8e8558" },
    { "SHA384", 56, "672a6a84e21a7362a67410c2bb9eb11ae261ce2d2c268f62d2eec44018a6570b614bfde6f3f68a0033bacb286a07fde8" },
    { "SHA384", 57, "73e95c9ee77bcd12d4942d6325dc233ae7d151c59829e60564381c03419b822d1bced933467decae84af14a5a655ca08" },
    { "SHA384", 63, "282dc61dd82cd104957add64c747fa575f4236ea7b925d3fc4fdce7b796fb4c4f70dfccecea3338d2918154c80a3963a" },
    { "SHA384", 64, "ca3c002457291452cc28bfa507a7435876b27eaff5b84ca0db0237e3c64d4f7e698de25e5de5807c863a209d18f44138" },
    { "SHA384", 65, "15e05c892ca5d55c5159fcdc5cd8a5ff2116346072691e87221d665b63aa6124b2e14c7df6162c39a1ed3be197ce9260" },
    { "SHA384", 111, "a17d5f8813530efd1109165a86202cce3f00f05608842d4741c8395566bc661b580a4cf0f140f0c2f9218d9119a73de9" },
    { "SHA384", 112, "be9642beb85944766a42e5060c341b4177ed6601b125b0e5adea280e2d25edfe8e241e3ea75dfd693b70c47e34fe1812" },
    { "SHA384", 113, "f7d4442ba67de591564b2d5805acf47e51873de9d3b8a24e6298783f8c505279fca98c2d850b5e0c73258ed31f30607e" },
    { "SHA384", 127, "955105c1e77d1ae54d13a38bfc803b14a2449914bec3d5c6e93eb283376b96a19150a362efadc6e24c6ea1f072db8055" },
    { "SHA384", 128, "f88b73fa7a52c3bffb9abbdddef52ba9123eca897fcc1ec1209518974b221e7c5682a645ec9eb52ecbef3cb0e62e6cb2" },
    { "SHA384", 129, "0cb55214c93bb0d03bd5ecae8994b7e1b0e4bbc3dfe162b8cff16be04d2515f6c5c096280511fe9996725b76d555e880" },
    { "SHA384", 135, "e70769b27bad867deebd2c7884d203e453e1fbee644408e0b0a0c0a8a502c4886c1ea24be24708ce67e0020b9e02bb68" },
    { "SHA384", 136, "029ece76072ef882a53d37db26e7641135cac7433908cf7577b67439e96e9e01a832a34c64116dd5ef98ec2b929fe623" },
    { "SHA384", 137, "496dc6e53935d7dd3e9153367ddc62d8ff864df6bb13038c4a1968e31ac49ff4029476a337d478a2cba45fba6e1d769f" },
    { "SHA384", 143, "fd82c615458fd4f9af3da3d41603dfc63d5c2a1090e245a0028f8adddf7e45971778c421b5b7637b940cb00efe3d44fe" },
    { "SHA384", 144, "e2ea1aec03f3c62714349f4502b225e312aaa143f73e62f3a100beb48e9341c8c6855b80d0bd16a5bd0ae382f3affb83" },
    { "SHA384", 200, "ad09dbe202141c2ef1e290bb605bf6f90961f0bb230f784c2b89bf5acc86325cc706a60c074f3345cd1088d941716050" },
    { "SHA384", 1000, "49313ed343d4947c21e210e61c3f7367389bc0f9889be99ea7edbb60063298443798efd05a070f992e83b27d7dcfd421" },
    { "SHA512", 0, "cf83e1357eefb8bdf1542850d66d8007d620e4050b5715dc83f4a921d36ce9ce47d0d13c5d85f2b0ff8318d2877eec2f63b931bd47417a81a538327af927da3e" },
    { "SHA512", 1, "d369286ac86b60fa920f6464d26becacd9f4c8bd885b783407cdcaa74fafd45a8b56b364b63f6256c3ceef26278a1c7799d4243a8149b5ede5ce1d890b5c7236" },
    { "SHA512", 55, "b44a446a7e5b4390295cc0ae01bb1ccd246a7b8489f02b83f0196a9f33eac88004b41a2be18fd2521421c9b314cd2b51034c90cd217067c3bbb1e3f4c44ae359" },
    { "SHA512", 56, "f62118fa1f3f32416d64c4fb6d3fab9ba6402be1126eb011c17c819e02b3125e682555627dab867a342bd89dbe02cf9d26e92e980b92a8e764e507df509f0806" },
    { "SHA512", 57, "1e5f435b6fbdb82b88dbdc256f5a5ff4c6f85805e584caeeff54a4f0f6e14d3c975bfdf110d34497f7c4e0969639978607c78b7abc24256aad38466383d91764" },
    { "SHA512", 63, "67d8f19078e86dd6d6f0d4cac16bb4b598c136fb4cd82ab030e7f4838a2860c522ca8700298eff28ae02ddd79e58b3671bfe9e4e34ec0f7902c216d503b4d047" },
    { "SHA512", 64, "ea6efe9caa71666ffc7df72ff3aa1bef526fb6c889099d5e1b2fb3e741148347c2cd24d085dd90c3072c172a24692a7fa2515d8fb16eabec76145f4f9e2de22b" },
    { "SHA512", 65, "3b3ccfec37ddcf9a137c9aeab24b576d1fe4e74cd608bafa6f69ed6fca6ca595f3f1789f49bb06603f08386b85f80a6688eb2dd9967faf7c2c43636c7da257fd" },
    { "SHA512", 111, "24ee1a9e1dab5f194510f434b3d87105d8534e33cb5f95a1058a8c3d2f956552dae6386f617d900ea5a163ef4b80129d70066f9983350c1316afa46f129f0568" },
    { "SHA512", 112, "6a8326661aaece34c6944982bb9b6ea825807faeededfea3a084f869d9b65d3a6e55474a48dac5a05547036ef7bb67ac64208512211e8c526203012483bcb08f" },
    { "SHA512", 113, "3dd291763b9299595894ac2b2ccc0704ca063c74cf6b6de70586ef1e0f8cbed2e61a09c070a2690cb0d760486f03c9699a4ac0c705b478a9ec0631350af994fa" },
    { "SHA512", 127, "9c041d346a1746981428c98f17364d434519281d2bf59ba445e2a1522501b72b863069e7cbb45235329dd4089ec5cf8abf3096930f6a0946e8ad05d07fabfa2c" },
    { "SHA512", 128, "3c51ccec933980e61ea1ad1e39803b0f02bcd8648aef8e2da8683bffd16b718cf61cb7430d161421f41d050160f17f1651cefb0f5a17725056990b68e8eb6bab" },
    { "SHA512", 129, "8ab897d29b702c8b05e351d3c50ed1758cda484df5d65273118e829146a847c40a90bf1346428f0170d773e5c8662826de838261683bd728d1f8c69a72a2e27c" },
    { "SHA512", 135, "60fa296b1cfa5395f00ff19e9be8b1e9f18eb4a326531c0fd030bae9c8dd6c57311cc4012fb616ca63f3604e10266a4064bb0ffa6a80059fdeb00d6e542963cf" },
    { "SHA512", 136, "3eb8ad462d7caf1f345021f44f2ec8df0d87fbca19b95787c7ce531c5c811e4a0be015424d90f723e0e80ae76e2bfc898ce527c4ec2b1b745f7f43b082d8637d" },
    { "SHA512", 137, "fb6ce1ba40785e7db5567a3e76bb2a9411ea4035e134be3df8af3246d9d6acb2d7719016db0b677d52705aeb9df923798bab0bf0f590593a051f725499067c06" },
    { "SHA512", 143, "7279e457058a6c1efe30c78e2cbe31e7ff5e0468df62c9d5de279620c05e57806fc8e391189e335f8baea37a76ff917972a530103a8e977168e69c3c1b43056b" },
    { "SHA512", 144, "56eda34962c12b7896c29a9f293840b8a1ac3b97ac8d6c7cd97e2801e783d8863576e13a9d48c3d3c0db2cff17962587538327441b520fc7b0d2a7743a457c2f" },
    { "SHA512", 200, "76a79c92900159f0236c45db9b7112a72d9048fafbc161bb7426be41b42dc219edc2c97f63cb5d1ebf77c971a3759f249e777daf627fe6769eed5e2166639dca" },
    { "SHA512", 1000, "85ea39758f5b3621eaf4f59f07ac1aa7848dd6e3a2618b2b064bb66eadf3e8ba3c85254a845911ff7873540873cc8a17a1d669d6dca6ee0afa7823463050a0fb" },
    { "SHA3-224", 0, "6b4e03423667dbb73b6e15454f0eb1abd4597f9a1b078e3f5b5a6bc7" },
    { "SHA3-224", 1, "5ac7b578c6965dfffd2d0aaf264e31e1075abf8e9f8ec65227317e90" },
    { "SHA3-224", 55, "0e8af623703c39acc03a00fc986a816f98dfb0117aee765e47950567" },
    { "SHA3-224", 56, "14fc1d6ef9b4ec1a9f1f7f789a29167b7a86eafd955e5b44d358ba24" },
    { "SHA3-224", 57, "1589fd429ee203d7aea0808a20c6a3512c355f7c3fb97c95f98fb8e9" },
    { "SHA3-224", 63, "9a10646a23dafb804c9104daa47e6cad7e489c6e9061d6bf5b253429" },
    { "SHA3-224", 64, "60cb3367af46298bc2e97d9929671dd986f59b07ccef4ec20b7bb802" },
    { "SHA3-224", 65, "75066e6a28316dd182fd1fc8eb23766661dcab692f497846e3c7f0a4" },
    { "SHA3-224", 111, "6c3af7a0e8cb78232334c1a2233a65a632d914fb7f6c38d7d8b80092" },
    { "SHA3-224", 112, "62604fb4d993084bd5207704709a48d11cf4e8d9df755035018193a1" },
    { "SHA3-224", 113, "ab28255dfac2fc1734dd47c8fe21f535c929ff98b24fff8f404aa010" },
    { "SHA3-224", 127, "c301d0bd709dd1dfdd543015ac4edb7419ecb0e74412b1120681e1b1" },
    { "SHA3-224", 128, "51de2d34d0342d18e013c3993382107c40a649453ca0c5ac9f4d62ad" },
    { "SHA3-224", 129, "bd5d85c2ec7e25108de1e701596b13d36c07586525ccc2e394c675cd" },
    { "SHA3-224", 135, "1bda6be3e97a591f503475a43ee1c69e247b3340ecd58283ee1ce389" },
    { "SHA3-224", 136, "4c6f6fcf72006630e5a398be22c22579797c93e68fb1dd1aa317885f" },
    { "SHA3-224", 137, "38b67b433a509f089a4ab7f7160641ea259679d6669378d9e7b08fa2" },
    { "SHA3-224", 143, "e001fc5d4ffd2db152dc2247aefd8f1dcfd371edb6f179072cdef1e2" },
    { "SHA3-224", 144, "fc34a07c9e66472a56d58797c2b2b80f56d47289fbdbd4021dacd6b3" },
    { "SHA3-224", 200, "68061dec38417a70fcfce9c56f0a5873da0d82e2413d8f8c4fbfbaa4" },
    { "SHA3-224", 1000, "8136657b0907ac51c9c9f14a8c00f3ba8228164dad3a4fde1cacb4ec" },
    { "SHA3-256", 0, "a7ffc6f8bf1ed76651c14756a061d662f580ff4de43b49fa82d80a4b80f8434a" },
    { "SHA3-256", 1, "415733a38975da5f451d27a3c42aa6ecb9b49e55466875b6c794606b7435083f" },
    { "SHA3-256", 55, "19b9adc4643b69519c0e3ece20f98c356e36c1bcf978111e1e3261448c164873" },
    { "SHA3-256", 56, "f0c79fba681b73ec679b0d478094b473c892fbf1db77cd59f090c162c820c270" },
    { "SHA3-256", 57, "e8e06dc604d9e77e3b86782bd6c44f6f53ac1c57e7fb18dfb10bdc6b60a2d17f" },
    { "SHA3-256", 63, "fb348f4f2a52412a04ce5210889a300c31eb058329234ef4a6fb7e5c202b541d" },
    { "SHA3-256", 64, "09ebeaca1c61e1183259804175e782655eae9f799014542a4e57349f910156ba" },
    { "SHA3-256", 65, "6b6504e6a67510ef4324995cfd4c5c8f5c13fb4135d387ebaa2f4ed927c28409" },
    { "SHA3-256", 111, "acb4121bcfee077ba1ceb2ef26823f82d2718c837922a8777eab4d374bf9d1ff" },
    { "SHA3-256", 112, "e2eb6759b9709c581315749d4b9132c70f62b6edbcb151f5503dfb703a44caab" },
    { "SHA3-256", 113, "26dd06fad1ea61070d3688827daabe2205da1e1fe354f1a1d26cb02c4d7dc0e0" },
    { "SHA3-256", 127, "0d05f30a26190083391a90a3645fd077841571bbfc99368747d66cf39843dd47" },
    { "SHA3-256", 128, "c0ed769c8962418c5c45d774310027994ba3d3b52676ba325e285fefb1e5469d" },
    { "SHA3-256", 129, "c51bfe0989ddc749d4ae1be9b44d8a7705e038aaccadf8977b7a7457d96653d7" },
    { "SHA3-256", 135, "029101410fcacecdf856979fc8c67f935111b264897ed6f12c1e06ef0a73d298" },
    { "SHA3-256", 136, "86a837a7574cfa27d7adac0a3a12a4c9c999de63c5b895d61704dd470ea64807" },
    { "SHA3-256", 137, "779dc973a5f221dec727456ed0a7be7dc48e4f389c52098995268b2b6d88aabb" },
    { "SHA3-256", 143, "ad4ff45cd61c9323507f727dccd4d4499e20bd165d03c3d442758b738b1a02d6" },
    { "SHA3-256", 144, "c6d7066a528829fe55e33525dcaeee55bddd1248b027eaabcb489fa4644d1220" },
    { "SHA3-256", 200, "857da31c3f09095692fe35a50a45be63da4acdee9cd96cadcceeca32e66c9fb2" },
    { "SHA3-256", 1000, "78e092eb36ef57b730b81f541d7c387e00e0c9f62906daf9c60824755f2b6b31" },
    { "SHA3-384", 0, "0c63a75b845e4f7d01107d852e4c2485c51a50aaaa94fc61995e71bbee983a2ac3713831264adb47fb6bd1e058d5f004" },
    { "SHA3-384", 1, "8fa2ce837c266acc202b29860340a52ef88338066d1e01fd33805ee042d2fe68d6e489ff90dc1053cddc6d5224145a72" },
    { "SHA3-384", 55, "bcb0cf7924fd518bf31ea0fb90f463628ee69506d1591a65c77f92fb1fba16c442791b7bd702472f10c439bb0e1fadfd" },
    { "SHA3-384", 56, "8174e6b3fbe9187aceaef5dca5261f579d024591e7278792ee0fa0e42b5245aa01d65e8d9c92f415dff9ae06100a524d" },
    { "SHA3-384", 57, "d182e2bff8a9546eaff542a5f281956c0b74a4f97afe770af66dad5526d9b108ae4be6b3a0e29c190c41c15ad07ac5eb" },
    { "SHA3-384", 63, "04b0daab00d8655a0da23c6e403fac9b379f30328589c1513b774662497813c14b2b1114c5866236dc82fd58c9f9042b" },
    { "SHA3-384", 64, "43c8f390be185763e1b7342966cb996a3d532565ea1856c3fc7ecdb65f10134bc36993b3e95c9b405f34eb4aa6b77992" },
    { "SHA3-384", 65, "5962c4bc3d9e903b6d2dc306d3cdcfe165b3ed9fa0169cf87a5705befc227f3f0b72803ca29be312f72e31a83ef09d39" },
    { "SHA3-384", 111, "c6724116f62fb74b3e7137e0a46ae4187c3c46f578abc5ada293247a887e730891da5e79b163bcccf27da094cc3bfc84" },
    { "SHA3-384", 112, "32631651583b28b991c2c6d9fa527c92904c56a4aec96b0b4f3c83cb2ba8044ead4c7a5a7fa170b721f28df39736e501" },
    { "SHA3-384", 113, "583986ff676dba43f718b09ea2583cb3e5b521a912949f81888bbe804aef6a4277f07b78d07960d5b5883022ef83469d" },
    { "SHA3-384", 127, "e5b80f59d0b1468f02b5ec41d903dc6bb5986b0ef72e40ecbbeeb85673a4bc26261df15e7ceb74bd17eba82bbf97691d" },
    { "SHA3-384", 128, "51730fd81661cdd478cc0052b48dc8ce7bb91e376e78d0fcda75336153e8d256fe03ee116563cda5300ea1fe703adfd1" },
    { "SHA3-384", 129, "e86c5b812aa898657e8739d4e5d7d9e3ecce049528ba5defbc35ed13a9cbe5e8294d5e1cfd3df8c68bc2219d0e4b248a" },
    { "SHA3-384", 135, "675e7c96bcde200956f03c633619d9c676a4df31068ba4600f76d646aff705babe11fd0d116ef50a5e860324994e105e" },
    { "SHA3-384", 136, "8e0781e5e39d1af266889c3e2f84c6c2bfa847552283b0ac1fa8052ee635e3c336f18196e9b1c131f668a585c4c734c6" },
    { "SHA3-384", 137, "13db07464dbef747a4fd4737baae82c3074bb62492a764ef04175834311c1906472564ecf939de235e140cd60a3e3446" },
    { "SHA3-384", 143, "cd482fed778298b7934541efa8f0942cae0da4dad42292c49e77335619c245a3ec420e79d46dd58f6a3437da474c3e70" },
    { "SHA3-384", 144, "49e652bd5170827c80ba28a310c59bb91204d3194c7ffae8a6e51322f009e6e9f02d14b506ec7700a4fa5091a4d9cbef" },
    { "SHA3-384", 200, "e20db61ae8b7300e5578948c94fc443d79c9ce3d482b62ba53de7771b5c9244f1d53615d0fca7431c29be7e4484a007e" },
    { "SHA3-384", 1000, "7ac1186ae19c68c465c9a1b44f0cd8e740f2dc317bafb2a3820c65638192d2e38400b480fc9c5a6e32dd385e20a6f485" },
    { "SHA3-512", 0, "a69f73cca23a9ac5c8b567dc185a756e97c982164fe25859e0d1dcc1475c80a615b2123af1f5f94c11e3e9402c3ac558f500199d95b6d3e301758586281dcd26" },
    { "SHA3-512", 1, "f22754c3a7479867d1636757ccd97acc3f78d6b2c4ccba8fc471fd607ea79d1b58b5a50efc9066503412c59e7b400c5d763406f2df5157570e89fd4ed3f2505d" },
    { "SHA3-512", 55, "e4f73dd389554b20dddb2f928e3faa6322033d8b436be50dd529dbcb2e91243585cadb5e232543b927342d8712320cb99d8f1797eb3742d7f048f5f9084ce5b7" },
    { "SHA3-512", 56, "4867edfe2b8ed95142e4730c4128f144f8f033e9ddb1413db94338b7e34171dacb082d0bc3c6f2592e049e0a9a6c3be8bb6989ad5bd951f8094cabb1fc58a5f2" },
    { "SHA3-512", 57, "d2c43e739e8df5e947b61efeb07716c44148e4c38194bcd0ff0e03646a836c7ec4c117f14ab51bfbc2cdef28e953282b6f1d089f068be8e82b551b2461f66c0f" },
    { "SHA3-512", 63, "bedd35f4960b9df18fdff90aca7a3f99659bd708e5df2d7e8a0bd70e86bcdf7aa443073209bf334030b0d9f49d3d5e7f473d67d8982abc9df0b66ba8ce73ccd0" },
    { "SHA3-512", 64, "0d6244c83efb7540ef0003ba1e97c7e169ce120f2ddbd9fc0a6aefa5f5e559d6c11d2c25ed3e0c2b36a0e6ba1f7fb30c0b27530b3c1db7b7ccd4ebbb7412169a" },
    { "SHA3-512", 65, "e07cb7d043ab34741a0204b39d87967a57c12a2cb3c577a858243f1e356421af3ab94939231a3d4c5bf9326a0d2a3beca507671a5e45078ae2cc9a2a00fa133a" },
    { "SHA3-512", 111, "4c78aa32af4be2e4cc56d70afc03fb6352cb9b7f1681d2a95a5b53d4368d729e0b78de49e81d641a1eecd2ab6bd53f415018e8ef9591fda74fd092f51349acd5" },
    { "SHA3-512", 112, "7b822ee9d3f64677b4112888c3976166e3bdff9bbc97502ac31d1c0e92695cc4922442ffbad4b247c1286624cbfe5d61fff84c9d6ac846598ff2af0c0e6ba12f" },
    { "SHA3-512", 113, "54f2211ce7384dd6b63076e630d87f156ac38f618f256fb328b4909db91f3e699cb3f568e26e0fd4523c4a6ca3ae7f676452ab910483dd05734e37feec457c6a" },
    { "SHA3-512", 127, "856bcb07a76255bef90259be930396928c086bbec997d92d243a602825eb0a25db3451d5d5fdd36f0ee9bfa706a5becc00610c02dd9670e1555a337744d47a47" },
    { "SHA3-512", 128, "0ad6426db344a44f4a3bdf25869015c67153a727f2ae74ecffd178311025e9e8b36a3c2a0bc3c07f4c7bb0df5e9b1eb13e65b31da1467823db2ddf941dd1c8c9" },
    { "SHA3-512", 129, "888bd9f14ccce993356c8404e36936f411e33928af0d04360a0368076bd02668a8a15e82ed0198494f0df528a2977f0271994cbdbad9592562ae52d0d59b540b" },
    { "SHA3-512", 135, "79e33714453b9b72b842700fa8eaa2584c5dad8a8e5827c58afe4e7ed08acc823c4cbb86b3931b3f230e435215e260ae46b7caf17eeef22a33242e0ede9f5f89" },
    { "SHA3-512", 136, "3d242d061983d0e9169756735a9bc1239fc12f1966e78a26e3634a3aa20bd0c57e3bcd28a2b4c07662ea77d277690c43716272d2d961801aaa7984d9ccef7b4a" },
    { "SHA3-512", 137, "dce802c17aa52b6adf53a2896be3f814668eb461f4633d7682eff8662fa427169ea2ebb72414d05dfaad214fa83fa7357e06f7177b8da0624c43bae7ce9ee501" },
    { "SHA3-512", 143, "e89794903ecd325ad35cbc75e6ecd7e9be9a57b1c3f2fc07d30eae9bdeefba6b98487c4c55a6ecf790b59c229b67dd32652b0015cb3e0ba87d491d2611efbab1" },
    { "SHA3-512", 144, "b7dc382ab825f6297fad012151fe7ccf57b7ff6e3e1015f648e1bdce18b9a0ce1105b71fb22f7d8cd825b0edbee47ac7025e166b2c3457814390a53f87820c0d" },
    { "SHA3-512", 200, "01d829a8f0b3d919ff7772cec56f39e9673070b410284eba514dcce1c34dc70129b5bf9539889fc61f0dadd5c53657aa678181acfb6d407a0a0bda1649f45535" },
    { "SHA3-512", 1000, "f29305db11dadf4974059e7403cc8db9bfa9ca0cd4cece9a16ad3fdbb839b6d4b2afdd993c74b92127939cdd076cfe3aaa2ef19c90de5dbfaf57d469a59c8ce6" },
    { "CRC32", 0, "00000000" },
    { "Adler32", 0, "00000001" },
    { "CRC32", 1, "70659eff" },
    { "Adler32", 1, "00240024" },
    { "CRC32", 55, "9d679ee6" },
    { "Adler32", 55, "cb4710f5" },
    { "CRC32", 56, "ae4367a4" },
    { "Adler32", 56, "dc64111d" },
    { "CRC32", 57, "a8c6f642" },
    { "Adler32", 57, "edb0114c" },
    { "CRC32", 63, "c97af171" },
    { "Adler32", 63, "5aea12f9" },
    { "CRC32", 64, "b87bb58e" },
    { "Adler32", 64, "6e431359" },
    { "CRC32", 65, "0b6ccee4" },
    { "Adler32", 65, "820313c0" },
    { "CRC32", 111, "61c20e96" },
    { "Adler32", 111, "5b7b220c" },
    { "CRC32", 112, "eabbef47" },
    { "Adler32", 112, "7dbb2240" },
    { "CRC32", 113, "8b5b6975" },
    { "Adler32", 113, "a036227b" },
    { "CRC32", 127, "8a6be51e" },
    { "Adler32", 127, "a50026b9" },
    { "CRC32", 128, "2e310c14" },
    { "Adler32", 128, "cbfe26fe" },
    { "CRC32", 129, "b79c0747" },
    { "Adler32", 129, "f348274a" },
    { "CRC32", 135, "40dcf542" },
    { "Adler32", 135, "e6d729a5" },
    { "CRC32", 136, "64241e45" },
    { "Adler32", 136, "11082a22" },
    { "CRC32", 137, "9fd4aacb" },
    { "Adler32", 137, "3b4f2a47" },
    { "CRC32", 143, "09e178c5" },
    { "Adler32", 143, "3d992bb8" },
    { "CRC32", 144, "bb0dcc0b" },
    { "Adler32", 144, "69a72c0e" },
    { "CRC32", 200, "bab2681b" },
    { "Adler32", 200, "fc8c3d3c" },
    { "CRC32", 1000, "4b232756" },
    { "Adler32", 1000, "41803453" },
};

static void test_hash_vectors(void) {
    char buf[512];
    for (size_t i = 0; i < sizeof VECTORS / sizeof VECTORS[0]; i++) {
        snprintf(buf, sizeof buf, "Hash[FromCharacterCode[Table[Mod[7 i + 3, 95] + 32, {i, 0, %d}]], \"%s\", "
                 "\"HexString\"]", VECTORS[i].n - 1, VECTORS[i].type);
        char want[200];
        snprintf(want, sizeof want, "\"%s\"", VECTORS[i].hex);
        check(buf, want);
    }
}

int main(void) {
    symtab_init();
    core_init();
    TEST(test_modular_inverse);
    TEST(test_kronecker_symbol);
    TEST(test_hash_reference);
    TEST(test_hash_vectors);
    printf("All crypto-head tests passed.\n");
    return 0;
}
