#include <tbb/parallel_for.h>
#include <vector>
#include <iostream>

int main() {
    int nsample = 1000;
    std::vector<int> data(nsample);

    // Parallelizing the for loop using TBB
    tbb::parallel_for(0, nsample, [&](int i) {
        data[i] = i * i;  // Example operation
    });

    // Print some results
    for (int i = 0; i < 10; ++i) {
        std::cout << data[i] << " ";
    }

    return 0;
}