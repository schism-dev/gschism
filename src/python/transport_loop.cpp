// transport_loop.cpp -- compiled host loop for the horizontal transport subcycle.
//
// computeTransport in schism_step.py calls run(dt) after the fluxes and the
// per-step inflow storage are ready. Each substep:
//   horizontalAdvectionPrepare(parity)
//   minTransportDt(parity), then copy the minimum
//   dtb = min(remaining_dt, that minimum over the GPUs)
//   horizontalAdvectionUpdate(dtb, parity)
// until remaining_dt is zero.
//
// parity = substep & 1. elem->tracers and prevTraces swap roles each substep:
// the update reads one and writes the other, so no copy runs between substeps.
// After an odd number of substeps the result is in prevTraces, and
// finishTransportSubcycle copies it back to elem->tracers once.
//
// Kernels stay in transport.cu and are compiled by CuPy. This file only launches
// them by CUfunction handle, on the null stream that CuPy uses.
// Built with g++ by loadTransportLoop() in schism_step.py.

#include <pybind11/pybind11.h>

#include <cuda.h>

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace py = pybind11;

static void cuCheck(CUresult r, const char* what)
{
    if (r != CUDA_SUCCESS) {
        const char* name = nullptr;
        cuGetErrorName(r, &name);
        throw std::runtime_error(std::string("transport_loop: ") + what + " failed: " +
                                 (name ? name : "unknown CUDA error"));
    }
}

struct CtxGuard {
    explicit CtxGuard(CUcontext c) { cuCheck(cuCtxPushCurrent(c), "cuCtxPushCurrent"); }
    ~CtxGuard() { CUcontext dummy; cuCtxPopCurrent(&dummy); }
};

static CUfunction getFunc(const py::dict& d, const char* key)
{
    if (!d.contains(key))
        throw std::runtime_error(std::string("transport_loop: missing kernel '") + key + "'");
    return reinterpret_cast<CUfunction>(static_cast<uintptr_t>(d[key].cast<uint64_t>()));
}

// One GPU. out and hostMin are allocated once and reused every substep.
struct DeviceLoop {
    int device = -1;
    CUcontext ctx = nullptr;
    int grid = 0, tpb = 0;
    CUfunction prepare = nullptr, minDt = nullptr, update = nullptr, finish = nullptr;
    CUdeviceptr out = 0;
    double* hostMin = nullptr;
};

class TransportLoop {
public:
    TransportLoop() { cuCheck(cuInit(0), "cuInit"); }

    ~TransportLoop()
    {
        for (auto& d : devs_) {
            if (!d.ctx) continue;
            if (cuCtxPushCurrent(d.ctx) != CUDA_SUCCESS) continue;
            if (d.out) cuMemFree(d.out);
            if (d.hostMin) cuMemFreeHost(d.hostMin);
            CUcontext dummy;
            cuCtxPopCurrent(&dummy);
            CUdevice dev;
            if (cuDeviceGet(&dev, d.device) == CUDA_SUCCESS) cuDevicePrimaryCtxRelease(dev);
        }
    }

    void addDevice(int device, int tpb, py::dict kernels)
    {
        if (started_)
            throw std::runtime_error("transport_loop: devices must be added before the first run");
        if (tpb < 1)
            throw std::runtime_error("transport_loop: tpb must be positive");

        DeviceLoop d;
        d.device = device;
        d.tpb = tpb;
        d.prepare = getFunc(kernels, "horizontalAdvectionPrepare");
        d.minDt   = getFunc(kernels, "minTransportDt");
        d.update  = getFunc(kernels, "horizontalAdvectionUpdate");
        d.finish  = getFunc(kernels, "finishTransportSubcycle");

        // The device's primary context: the same one CuPy uses.
        CUdevice dev;
        cuCheck(cuDeviceGet(&dev, device), "cuDeviceGet");

        // The kernels loop over element and level with a grid stride, so the grid does not depend
        // on the mesh. One full wave: every SM gets as many blocks as it can hold threads.
        int numSM = 0, threadsPerSM = 0;
        cuCheck(cuDeviceGetAttribute(&numSM, CU_DEVICE_ATTRIBUTE_MULTIPROCESSOR_COUNT, dev),
                "cuDeviceGetAttribute(SM count)");
        cuCheck(cuDeviceGetAttribute(&threadsPerSM, CU_DEVICE_ATTRIBUTE_MAX_THREADS_PER_MULTIPROCESSOR, dev),
                "cuDeviceGetAttribute(threads per SM)");
        d.grid = numSM * (threadsPerSM / tpb);
        cuCheck(cuDevicePrimaryCtxRetain(&d.ctx, dev), "cuDevicePrimaryCtxRetain");
        CtxGuard g(d.ctx);
        cuCheck(cuMemAlloc(&d.out, sizeof(double)), "cuMemAlloc(out)");
        cuCheck(cuMemAllocHost(reinterpret_cast<void**>(&d.hostMin), sizeof(double)),
                "cuMemAllocHost");

        devs_.push_back(d);
    }

    // Python must have finished the launches that fill Qh and the stored inflow.
    // Returns the number of substeps.
    int run(double dt)
    {
        if (devs_.empty())
            throw std::runtime_error("transport_loop: no device registered");
        started_ = true;

        double remaining = dt;
        int parity = 0;
        int numSubsteps = 0;
        while (remaining > 0.0) {
            numSubsteps++;
            // prepare reads a neighbour's tracers, and minTransportDt reads a
            // neighbour's N and D. Those neighbours can sit on the other GPU, so
            // every device finishes the previous update before any device starts
            // prepare, and every device finishes prepare before minTransportDt.
            for (auto& d : devs_) {
                CtxGuard g(d.ctx);
                void* prepArgs[] = { &parity };
                launch(d.prepare, d, prepArgs);
            }
            syncAll();

            double dtb = remaining;
            for (auto& d : devs_) {
                CtxGuard g(d.ctx);

                // minTransportDt reduces with atomicMin, so out starts at 1e34.
                d.hostMin[0] = 1e34;
                cuCheck(cuMemcpyHtoD(d.out, d.hostMin, sizeof(double)), "reset min");

                void* minArgs[] = { &d.out, &parity };
                launch(d.minDt, d, minArgs);
                cuCheck(cuMemcpyDtoH(d.hostMin, d.out, sizeof(double)), "copy min");
                if (d.hostMin[0] < dtb) dtb = d.hostMin[0];
            }
            for (auto& d : devs_) {
                CtxGuard g(d.ctx);
                void* updArgs[] = { &dtb, &parity };
                launch(d.update, d, updArgs);
            }
            syncAll();
            remaining -= dtb;
            parity ^= 1;
        }

        // parity is 1 after an odd number of substeps: the result is in prevTraces.
        if (parity) {
            for (auto& d : devs_) {
                CtxGuard g(d.ctx);
                launch(d.finish, d, nullptr);
            }
            syncAll();
        }
        return numSubsteps;
    }

private:
    void launch(CUfunction f, DeviceLoop& d, void** args)
    {
        cuCheck(cuLaunchKernel(f, d.grid, 1, 1, d.tpb, 1, 1, 0, nullptr, args, nullptr),
                "cuLaunchKernel");
    }

    void syncAll()
    {
        for (auto& d : devs_) {
            CtxGuard g(d.ctx);
            cuCheck(cuCtxSynchronize(), "cuCtxSynchronize");
        }
    }

    std::vector<DeviceLoop> devs_;
    bool started_ = false;
};

PYBIND11_MODULE(transport_loop, m)
{
    m.doc() = "Compiled host loop for the horizontal transport subcycle";
    py::class_<TransportLoop>(m, "TransportLoop")
        .def(py::init<>())
        .def("addDevice", &TransportLoop::addDevice,
             py::arg("device"), py::arg("tpb"), py::arg("kernels"))
        .def("run", &TransportLoop::run, py::arg("dt"));
}
