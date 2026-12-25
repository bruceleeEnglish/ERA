// A float buffer in an unlinked temporary file.  Its pages are page cache, which the kernel can write out under memory
// pressure, instead of anonymous memory that must stay resident.  EraIndex::build() uses it for the PCA-projected base
// of 10M-scale data (10M x 1024 floats = 41 GB) and for the copy of the segment that it encodes (up to 18 GB more).
// Directory: $ERA_SPILL_DIR, default the working directory.
#pragma once

#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>

#include <algorithm>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

namespace era {

class SpillBuffer {
    size_t bytes_;
    float* p_ = nullptr;

   public:
    explicit SpillBuffer(size_t floats) : bytes_(std::max<size_t>(floats, 1) * sizeof(float)) {
        const char* dir = std::getenv("ERA_SPILL_DIR");
        const std::string pattern = std::string(dir != nullptr ? dir : ".") + "/era_spill_XXXXXX";
        std::vector<char> name(pattern.begin(), pattern.end());
        name.push_back('\0');
        const int fd = mkstemp(name.data());
        if (fd < 0) throw std::runtime_error("SpillBuffer: cannot create a temporary file " + pattern);
        unlink(name.data());   // the space is returned when the mapping goes
        if (ftruncate(fd, static_cast<off_t>(bytes_)) != 0) {
            close(fd);
            throw std::runtime_error("SpillBuffer: cannot size the temporary file");
        }
        void* p = mmap(nullptr, bytes_, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        close(fd);
        if (p == MAP_FAILED) throw std::runtime_error("SpillBuffer: mmap failed");
        p_ = static_cast<float*>(p);
    }
    ~SpillBuffer() { munmap(p_, bytes_); }
    SpillBuffer(const SpillBuffer&) = delete;
    SpillBuffer& operator=(const SpillBuffer&) = delete;
    [[nodiscard]] float* data() const { return p_; }
};

}  // namespace era
