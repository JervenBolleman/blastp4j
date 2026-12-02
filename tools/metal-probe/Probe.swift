// Answers the go/no-go for docs/gpu-ideas.md: does a GitHub macOS runner (an Apple Silicon VM)
// expose a Metal device that can actually run a compute kernel, or only a display adapter?
// Creating MTLCreateSystemDefaultDevice() is not the test; dispatching a threadgroup is.
import Metal
import Foundation

let source = """
#include <metal_stdlib>
using namespace metal;
// The shape blastp4j would use: a shifted residue indexing a substitution matrix.
kernel void probe(device const uchar *query   [[buffer(0)]],
                  device const uchar *subject [[buffer(1)]],
                  device const int   *matrix  [[buffer(2)]],
                  device int         *out     [[buffer(3)]],
                  uint gid [[thread_position_in_grid]]) {
    int q = (int) query[gid];
    int s = (int) subject[gid];
    out[gid] = matrix[(q << 5) + s];
}
"""

guard let device = MTLCreateSystemDefaultDevice() else {
    print("NO METAL DEVICE")
    exit(1)
}
print("device: \(device.name)")
print("unified memory: \(device.hasUnifiedMemory)")
print("max threads per threadgroup: \(device.maxThreadsPerThreadgroup)")
print("recommended working set: \(device.recommendedMaxWorkingSetSize / (1024 * 1024)) MB")
for (name, f) in [("apple7", MTLGPUFamily.apple7), ("apple8", .apple8), ("metal3", .metal3)] {
    print("supports \(name): \(device.supportsFamily(f))")
}

let n = 1 << 20
let library = try device.makeLibrary(source: source, options: nil)
guard let fn = library.makeFunction(name: "probe"),
      let queue = device.makeCommandQueue() else {
    print("NO PIPELINE")
    exit(1)
}
let pipeline = try device.makeComputePipelineState(function: fn)

var query = [UInt8](repeating: 0, count: n)
var subject = [UInt8](repeating: 0, count: n)
var matrix = [Int32](repeating: 0, count: 32 * 32)
for i in 0 ..< n { query[i] = UInt8(i % 25); subject[i] = UInt8((i / 25) % 25) }
for i in 0 ..< (32 * 32) { matrix[i] = Int32(i) - 512 }

let qb = device.makeBuffer(bytes: &query, length: n, options: .storageModeShared)!
let sb = device.makeBuffer(bytes: &subject, length: n, options: .storageModeShared)!
let mb = device.makeBuffer(bytes: &matrix, length: 32 * 32 * 4, options: .storageModeShared)!
let ob = device.makeBuffer(length: n * 4, options: .storageModeShared)!

func dispatch(_ state: MTLComputePipelineState, _ items: Int, bind: Bool) -> Double {
    let start = DispatchTime.now()
    let buffer = queue.makeCommandBuffer()!
    let encoder = buffer.makeComputeCommandEncoder()!
    encoder.setComputePipelineState(state)
    if bind {
        encoder.setBuffer(qb, offset: 0, index: 0)
        encoder.setBuffer(sb, offset: 0, index: 1)
        encoder.setBuffer(mb, offset: 0, index: 2)
        encoder.setBuffer(ob, offset: 0, index: 3)
    }
    encoder.dispatchThreads(MTLSize(width: items, height: 1, depth: 1),
                            threadsPerThreadgroup: MTLSize(width: min(state.maxTotalThreadsPerThreadgroup, 256), height: 1, depth: 1))
    encoder.endEncoding()
    buffer.commit()
    buffer.waitUntilCompleted()
    if let error = buffer.error { print("DISPATCH FAILED: \(error)"); exit(1) }
    return Double(DispatchTime.now().uptimeNanoseconds - start.uptimeNanoseconds) / 1e6
}

// Every number below is one dispatch at a time, waited on to completion: the slow serial measurement
// the plan calls for, because this machine has no counters and nothing else is honest here.
let first = dispatch(pipeline, n, bind: true)

// Check every element against the host, including the high bits the shift puts there: a backend that
// keeps `q << 5` at byte width loses them, which is the bug this project has hit twice.
let out = ob.contents().bindMemory(to: Int32.self, capacity: n)
for i in 0 ..< n {
    let expected = matrix[(Int(query[i]) << 5) + Int(subject[i])]
    if out[i] != expected {
        print("WRONG at \(i): \(out[i]) != \(expected)")
        exit(1)
    }
}

var warm: [Double] = []
for _ in 0 ..< 20 { warm.append(dispatch(pipeline, n, bind: true)) }
warm.sort()

// An empty kernel over one work item: everything a dispatch costs before any work happens.
let empty = try device.makeLibrary(source: "#include <metal_stdlib>\nkernel void nothing() {}", options: nil)
let emptyState = try device.makeComputePipelineState(function: empty.makeFunction(name: "nothing")!)
var overhead: [Double] = []
for _ in 0 ..< 20 { overhead.append(dispatch(emptyState, 1, bind: false)) }
overhead.sort()

print(String(format: "%d work items, first dispatch: %.3f ms", n, first))
print(String(format: "%d work items, 20 more: median %.3f ms, min %.3f, max %.3f", n, warm[10], warm[0], warm[19]))
print(String(format: "empty kernel, 1 work item, 20 dispatches: median %.3f ms, min %.3f, max %.3f", overhead[10], overhead[0], overhead[19]))
print(String(format: "so the work itself is about %.3f ms and a launch costs about %.3f ms", warm[10] - overhead[10], overhead[10]))
print("METAL COMPUTE WORKS")
