// 收敛斑退出 FFT 批次。只缩短批长，绝不改变 nx、ny 或在途迭代的次序。
#pragma once
#include "search.cuh"
#include <memory>

struct ActiveFft {
    struct Level {
        Shape g;
        Plan forward, reverse;
        explicit Level(Shape shape) : g(shape), forward(g, 2, true), reverse(g, 2, false) {}
    };
    Elastic &op;
    Device<Slots> device{1};
    Slots map{};
    vector<std::unique_ptr<Level>> levels;
    int used = 0, products = 0, transforms = 0, changes = 0;

    ActiveFft(Elastic &op, bool dynamic) : op(op) {
        if (!dynamic)
            return;
        Shape next = op.g;
        next.slots = device.p;
        while (next.b > 1) {
            next.b /= 2;
            levels.push_back(std::make_unique<Level>(next));
        }
    }
    void reset(Shape &geometry) {
        geometry.slots = nullptr;
        used = products = transforms = changes = 0;
    }
    void apply() {
        ++products;
        if (!used) {
            op.apply();
            transforms += op.g.b;
        } else {
            auto &level = *levels[used - 1];
            op.apply(level.g, level.forward, level.reverse);
            transforms += level.g.b;
        }
    }
    void shrink(Shape &geometry, const vector<State> &st) {
        if (used == int(levels.size()))
            return;
        int count = 0;
        for (const auto &s : st)
            count += s.status == Active;
        // 仅在两个完整迭代之间收缩。Restart 在调用前已经恢复为 Active。
        int next = used;
        while (next < int(levels.size()) && count <= levels[next]->g.b)
            ++next;
        if (next == used)
            return;
        used = next;
        ++changes;
        // 剩余空位用零输入占位。若不清空，将把旧窗口边带混入下一次线性卷积。
        map = {};
        int lane = 0;
        for (int k = 0; k < geometry.b; k++) {
            if (st[k].status != Active)
                continue;
            map.lane[k] = lane;
            map.patch[lane++] = k;
        }
        device.put(&map);
        geometry.slots = device.p;
        CUDA(cudaMemsetAsync(op.input.p, 0,
                             2 * levels[used - 1]->g.b * geometry.n * sizeof(double)));
    }
};
