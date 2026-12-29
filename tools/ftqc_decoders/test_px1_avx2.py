"""Bit-for-bit differential and alias checks for the optional PX1 check sweep."""
import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import unittest


SOURCE = r"""
#include "px1_avx2.hpp"
#include <algorithm>
#include <cstring>
#include <stdexcept>

static void require(bool ok, const char *what) {
    if (!ok) throw std::runtime_error(what);
}

int main() {
    using namespace px1_avx2;
    const size_t ptr[]={0,3,5}, decreasing[]={0,3,1};
    const int valid[]={1,0,2,2,1}, alias[]={1,0,1,2,1}, beyond[]={3,0,1,2,1};
    require(unique(2,3,ptr,valid), "cross-row reuse");
    require(!unique(2,3,ptr,alias), "duplicate destination");
    require(!unique(2,3,ptr,beyond), "range");
    require(!unique(2,3,decreasing,valid), "offset order");
    require(!unique(2,3,ptr,nullptr) && !unique(2,3,nullptr,valid), "missing arrays");
    if (!available()) return 77;

    // One 8-wide row with known signs, unique minimum and exact dyadic weights.
    int columns[]={0,1,2,3,4,5,6,7};
    size_t row[]={0,8};
    uint8_t bit[]={0};
    float prior[]={-1,2,3,4,5,6,7,8}, messages[8]={}, temp[8]={};
    sweep(1,row,columns,bit,prior,messages,temp,0.5f,10.f);
    require(messages[0]==1.f && prior[0]==0.f,"minimum");
    for (int j=1;j<8;++j) require(messages[j]==-0.5f && prior[j]==j+0.5f,"other signs");

    const auto before=completed.load();
    {
        Count activity;
        for(int deg=1;deg<=129;++deg) for(int scenario=0;scenario<16;++scenario) {
            // Two sequential rows touch the same variables in opposite order.
            const size_t p[]={0,0,size_t(deg),2*size_t(deg)};
            const uint8_t syn[]={0,uint8_t(scenario&1),uint8_t((scenario>>1)&1)};
            std::vector<int> vars;
            std::vector<float> x(deg), y(2*deg), scratch(deg);
            for(int j=0;j<deg;++j) {
                vars.push_back(j);
                x[j]=float((j*13+17*scenario)%89-44)/7.f;
                if (scenario==0) x[j]=(j%2 ? -0.0f : 0.0f);
                if (scenario==1) x[j]=(j%2 ? -1.f : 1.f);
                if (scenario==2) x[j]=(j==deg-1 ? -0.25f : 2.f);
                if (scenario==3) x[j]=(j==0 || j==8 ? 0.5f : -2.f);
                if (scenario==4 && j==0) x[j]=std::numeric_limits<float>::infinity();
                if (scenario==5 && j==deg-1) x[j]=-std::numeric_limits<float>::infinity();
            }
            for(int j=deg-1;j>=0;--j) vars.push_back(j);
            if (scenario>5) for(int j=0;j<2*deg;++j) y[j]=float((j*7+scenario)%23-11)/9.f;
            auto expected=x, previous=y;
            float alpha=scenario%2 ? 0.7f : 1.f, cap=scenario%3 ? 5.f : 1.f;
            for(int pass=0;pass<3;++pass) {
                scalar(3,p,vars.data(),syn,expected.data(),previous.data(),scratch.data(),alpha,cap);
                sweep(3,p,vars.data(),syn,x.data(),y.data(),scratch.data(),alpha,cap);
                require(!std::memcmp(x.data(),expected.data(),x.size()*sizeof(float)), "posterior bytes");
                require(!std::memcmp(y.data(),previous.data(),y.size()*sizeof(float)), "edge bytes");
            }
        }
    }
    require(completed.load()>before,"no vector groups");
    std::cout<<"6192 matched sweeps"<<std::endl;
}
"""


@unittest.skipUnless(platform.machine() in ("x86_64", "AMD64"), "x86-only implementation")
class TestPX1AVX2(unittest.TestCase):
    def test_ordered_sweeps(self):
        compiler = shutil.which(os.environ.get("CXX", "g++"))
        self.assertTrue(compiler, "C++17 compiler required")
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "sweeps"
            subprocess.run([compiler, "-O2", "-std=c++17", "-ffp-contract=off", "-x", "c++",
                            "-I", str(Path(__file__).resolve().parent / "accel"), "-", "-o", str(exe)],
                           input=SOURCE, text=True, check=True)
            result = subprocess.run([str(exe)], text=True, capture_output=True)
            if result.returncode == 77:
                self.skipTest("AVX2 unavailable")
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout.strip(), "6192 matched sweeps")


if __name__ == "__main__":
    unittest.main()
